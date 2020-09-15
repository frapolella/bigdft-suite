"""
This module contains some wrappers for using OpenBabel to perform
various operations on BigDFT molecules.

https://open-babel.readthedocs.io/en/latest/UseTheLibrary/Python.html
"""


def convert_atom_to_babel(atom):
    """
    Given a BigDFT atom, this routine creates the open babel
    equivalent.

    Args:
      atom (BigDFT.Atoms.Atom): the atom to convert.

    Returns:
      (openbabel.OBAtom): an open babel atom type.
    """
    from openbabel.openbabel import OBAtom
    a = OBAtom()

    pos = atom.get_position(units="angstroem")
    a.SetVector(pos[0], pos[1], pos[2])
    a.SetAtomicNum(atom.atomic_number)

    if atom.q0 is not None:
        a.SetPartialCharge(atom.q0)

    return a


def convert_frag_to_babel(frag):
    """
    Convert a BigDFT fragment to an open babel molecule.

    Args:
      frag (BigDFT.Fragments.Fragment): the fragment to convert.

    Warning:
      This routine will first look at the connectivity information in a
      system's conmat member. If it is not present, it will automatically
      guess the connectivity and bond order using OpenBabel.

      If there is information in conmat, but any of the bonds have a value
      less than or equal to zero, this will call PerceiveBondOrders and
      replace all the bond order values with OpenBabel's best guess. If
      this occurs, a warning will be generated.

    Returns:
      (openbabel.OBMol): an open babel type molecule.
    """
    from openbabel.openbabel import OBMol
    from warnings import warn

    # Insert the atoms.
    mol = OBMol()
    for i, at in enumerate(frag):
        obat = convert_atom_to_babel(at)
        obat.SetId(i)
        mol.AddAtom(obat)

    # Add the bonds.
    if frag.conmat is not None:  # Use information from BigDFT
        bolist = []
        for i in frag.conmat:
            for j in frag.conmat[i]:
                if i > j:
                    mol.AddBond(i+1, j+1, int(frag.conmat[i][j]))
                    bolist.append(int(frag.conmat[i][j]))
        for bo in bolist:
            if bo <= 0:
                mol.PerceiveBondOrders()
                warn("Bond orders appears incorrect. "
                     "Triggering perceive bond orders.")
                break
    else:  # Use openbabel to automatically determine bonds.
        mol.ConnectTheDots()
        mol.PerceiveBondOrders()

    return mol


def convert_babel_to_frag(mol):
    """
    Convert an openbabel molecule to a BigDFT fragment.

    Args:
      mol (OBMol): the molecule to compute.

    Returns:
      (BigDFT.Fragments.Fragment): a BigDFT representation of the fragment.
    """
    from BigDFT.Atoms import Atom, number_to_symbol
    from BigDFT.Fragments import Fragment

    frag = Fragment()
    for i in range(0, mol.NumAtoms()):
        obat = mol.GetAtomById(i)
        sym = number_to_symbol(obat.GetAtomicNum())
        pos = [obat.GetX(), obat.GetY(), obat.GetZ()]

        frag += [Atom({sym: pos, "units": "angstroem"})]

    return frag


def compute_fragment_smiles(frag):
    """
    Computes the SMILES representation of a given fragment.

    Args:
      frag (BigDFT.Fragments.Fragment): the fragment to compute the
        representation of.

    Return:
      (str): the smiles representation of this molecule.
    """
    from openbabel.openbabel import OBConversion

    conv = OBConversion()
    mol = convert_frag_to_babel(frag)
    conv.SetOutFormat("SMI")

    retstr = conv.WriteString(mol)
    retstr = retstr.replace("\n", "")
    retstr = retstr.replace("\t", "")

    return retstr


def compute_fragment_fingerprint(frag, fps="fp2"):
    """
    Computes the fingerprint for a particular fragment.

    Args:
      frag (BigDFT.Fragments.Fragment): the fragment to compute the
        representation of.
      fps (str): the type of finger print to compute.

    Return:
      (openbabel.OBFingerprint): a fingerprint for this fragment.
    """
    from pybel import Molecule

    mol = convert_frag_to_babel(frag)
    pybelmol = Molecule(mol)

    return pybelmol.calcfp(fps)


def fragment_energy(frag, forcefield="MMFF94"):
    """
    Compute the energy of a fragment using an openbabel forcefield.

    Args:
      frag (BigDFT.Fragments.Fragment): the fragment to compute.
      forcefield (str): the type of forcefield to use.

    Returns:
      (float): the energy value computed.
    """
    from openbabel.openbabel import OBForceField

    # Setup the forcefield
    ff = OBForceField.FindForceField(forcefield)
    mol = convert_frag_to_babel(frag)
    ff.Setup(mol)

    # Call the energy routine.
    return ff.Energy()


def system_energy(sys, forcefield="MMFF94"):
    """
    Compute the energy of a system using an openbabel forcefield.

    Args:
      frag (BigDFT.Systems.System): the system to compute.
      forcefield (str): the type of forcefield to use.

    Returns:
      (float): the energy value computed.
    """
    from BigDFT.Fragments import Fragment
    # Convert to a fragment
    fullfrag = Fragment(system=sys)

    return fragment_energy(fullfrag, forcefield=forcefield)


def optimize_fragment(frag, forcefield="MMFF94", method="SteepestDescent",
                      steps=1000, econv=1e-6, constraints=None, verbose=False):
    """
    Optimize the geometry of a given fragment.

    Args:
      frag (BigDFT.Fragments.Fragment): the fragment to optimize.
      forcefield (str): the type of forcefield to use.
      constraints (list): for each atom, list whether it if frozen or not.
      verbose (bool): if True, the openbabel output will be printed.

    Returns:
      (BigDFT.Fragments.Fragment): a new fragment with the optimized positions.
    """
    from openbabel.openbabel import OBForceField, OBFF_LOGLVL_LOW

    # Setup the forcefield
    ff = OBForceField.FindForceField(forcefield)
    mol = convert_frag_to_babel(frag)
    ff.Setup(mol)
    if verbose:
        ff.SetLogToStdOut()
        ff.SetLogLevel(OBFF_LOGLVL_LOW)

    # Setup the constraints.
    if constraints:
        _setup_constraints(ff, constraints)

    # Call the optimization routine.
    if method == "SteepestDescent":
        ff.SteepestDescent(steps, econv)
    elif method == "ConjugateGradients":
        ff.ConjugateGradients(steps, econv)
    else:
        raise ValueError("Invalid minimization method.")

    # Extract out the the positions.
    ff.GetCoordinates(mol)
    newfrag = convert_babel_to_frag(mol)

    return newfrag


def optimize_system(sys, forcefield="MMFF94", method="SteepestDescent",
                    steps=1000, econv=1e-6, verbose=False):
    """
    Optimize the geometry of a given system.

    Args:
      sys (BigDFT.Systems.System): the system to optimize.
      forcefield (str): the type of forcefield to use.
      verbose (bool): if True, the openbabel output will be printed.

    Returns:
      (BigDFT.Systems.System): a new system with the optimized positions.
    """
    return _sys_runner(sys, optimize_fragment,
                       forcefield=forcefield, method=method,
                       steps=steps, econv=econv, verbose=verbose)


def fragment_molecular_dynamics(frag, steps, temperature, forcefield="MMFF94",
                                timestep=0.001, constraints=None,
                                verbose=False):
    """
    Run molecular dynamics on a given fragment..

    Args:
      sys (BigDFT.Systems.System): the fragment to run.
      steps (int): the number of MD steps to take.
      temperature (float): temperature in K.
      timestep (float): time step in picoseconds.
      forcefield (str): the type of forcefield to use.
      constraints (list): for each atom, list whether it if frozen or not.
      verbose (bool): if True, the openbabel output will be printed.

    Returns:
      (BigDFT.Systems.System): a new system with the optimized positions.
    """
    from openbabel.openbabel import OBForceField, OBFF_LOGLVL_LOW

    # Setup the calculation
    ff = OBForceField.FindForceField(forcefield)
    mol = convert_frag_to_babel(frag)
    ff.Setup(mol)
    if verbose:
        ff.SetLogToStdOut()
        ff.SetLogLevel(OBFF_LOGLVL_LOW)

    # Setup the constraints.
    if constraints:
        _setup_constraints(ff, constraints)

    ff.MolecularDynamicsTakeNSteps(steps, temperature, timestep)

    ff.GetCoordinates(mol)
    newfrag = convert_babel_to_frag(mol)

    return newfrag


def system_molecular_dynamics(sys, steps, temperature, timestep=0.001,
                              forcefield="MMFF94", verbose=False):
    """
    Run molecular dynamics on a given system.

    Args:
      sys (BigDFT.Systems.System): the system to run.
      steps (int): the number of MD steps to take.
      temperature (float): temperature in K.
      timestep (float): time step in picoseconds.
      forcefield (str): the type of forcefield to use.
      verbose (bool): if True, the openbabel output will be printed.

    Returns:
      (BigDFT.Systems.System): a new system with the optimized positions.
    """
    return _sys_runner(sys, fragment_molecular_dynamics,
                       forcefield=forcefield, steps=steps,
                       temperature=temperature, timestep=timestep,
                       verbose=verbose)


def _setup_constraints(forcefield, constraints):
    """
    This helper routine takes a list of constraints and updates
    as forcefield with those values.
    """
    constr = forcefield.GetConstraints()
    for i in range(0, len(constraints)):
        if constraints[i] is None:
            continue
        elif constraints[i] == "fxyz" or constraints[i] == "f":
            constr.AddAtomConstraint(i+1)
        elif constraints[i] == "fx":
            constr.AddAtomXConstraint(i+1)
        elif constraints[i] == "fy":
            constr.AddAtomYConstraint(i+1)
        elif constraints[i] == "fz":
            constr.AddAtomZConstraint(i+1)
    forcefield.SetConstraints(constr)


def _sys_runner(sys, routine, **kwargs):
    """
    This is a generic helper routine that allows us to automatically convert
    a system to a fragment, run some operation on it, and convert back.
    """
    from BigDFT.Fragments import Fragment
    from copy import deepcopy

    # The system to output
    outsys = deepcopy(sys)

    # Convert the system to a fragment.
    fullfrag = Fragment(system=outsys)

    # Setup the constraints
    constraint_list = []
    counter = 0
    for frag in sys.values():
        for at in frag:
            constraint_list.append(frag.frozen)
            counter = counter + 1

    # Optimize
    optfrag = routine(fullfrag, constraints=constraint_list, **kwargs)

    # Convert back
    counter = 0
    for fragid in outsys:
        for i in range(0, len(outsys[fragid])):
            outsys[fragid][i] = optfrag[counter]
            counter = counter + 1

    return outsys


def _example():
    """Example of using OpenBabel interoperability"""
    from BigDFT.Systems import System
    from BigDFT.Fragments import Fragment
    from BigDFT.IO import XYZReader
    from os.path import join

    # Read in a system.
    sys = System()
    sys["FRA:1"] = Fragment()
    with XYZReader(join("Database", "XYZs", "CH4.xyz")) as ifile:
        for at in ifile:
            sys["FRA:1"] += Fragment([at])

    # We can compute the smiles representation.
    print(compute_fragment_smiles(sys["FRA:1"]))

    # The energy.
    print(system_energy(sys, forcefield="UFF"))

    # Optimize the geometry.
    sys2 = optimize_system(sys, forcefield="UFF")
    print(system_energy(sys2, forcefield="UFF"))


if __name__ == "__main__":
    _example()
