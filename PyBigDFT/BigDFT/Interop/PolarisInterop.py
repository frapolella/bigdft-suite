"""A module to define typical operations that can be done on biological systems
   starting from the API and the PDB standards employed in the Polaris code

"""


def read_polaris_pdb(pdbfile, chain_as_letter=False):
    """
    Read coordinates in the PDB format of POLARIS

    Args:
       pdbfile (str): path of the input file
       chain_as_letter (bool): If True, the fifth column
           is assumed to contain a letter

    Warning:
       Assumes Free Boundary conditions for the molecule.
       Only accepts atoms that have one letter in the symbol.
       Switch representation if there is a single letter in the fifth column

    Returns:
       System: A system class
    """
    from BigDFT.Fragments import Fragment
    from BigDFT.Systems import System, GetFragId
    from BigDFT.Atom import Atom
    sys = System()
    units = 'angstroem'
    with open(pdbfile) as ifile:
            for line in ifile:
                if 'ATOM' not in line:
                    continue
                atomline = line.split()
                if chain_as_letter:
                    iat, name, frag, letter, ifrag, x, y, z = atomline[1:9]
                    chain = letter
                else:
                    iat, name, frag, ifrag, x, y, z, chlett = atomline[1:9]
                    chain = chlett[2]
                atdict = {str(name[:1]): map(float, [x, y, z]),
                          'frag': [chain+'-'+frag, int(ifrag)], 'name': name}
                fragid = GetFragId(atdict, iat)
                if fragid not in sys:
                    sys[fragid] = Fragment()
                sys[fragid].append(Atom(atdict, units=units))
    return sys


def split_pdb_trajectory(directory, filename, prefix):
    """
    Split a trajectory file into various PDB files containing a single
    snapshot.

    Args:
        directory (str): the path of the directory in which the trajectory
            file exists
        filename (str): the trajectory file name
        prefix (str): the name to be provided to the resulting files.
           Files are numbered by prefix_0,_1, etc.

    Returns:
        list: list of the files created, including the directory
    """
    files_to_treat = []
    from os.path import join
    f = open(join(directory, filename))
    fileid = 0
    for line in f.readlines():
        if 'CRYST1' in line:
            newfilename = join(directory, prefix + str(fileid) + '.pdb')
            newf = open(newfilename, 'w')
        newf.write(line)
        if 'ENDMDL' in line:
            newf.close()
            files_to_treat.append(newfilename)
            fileid += 1
    f.close()
    return files_to_treat


def convert_pdb(filein, fileout, **kwargs):
    """
    Call the `func:read_polaris_pdb` function to convert the system, and verify
    that the converted filename is giving the same system.

    Args:
        filein (str): input file path
        fileout (str): output file path. Can be identical to filein
        **kwargs: arguments to be passed to `func:read_polaris_pdb`

    Returns:
        tuple: the systems read from filein and fileout, respectively
    """
    from BigDFT.IO import read_pdb, write_pdb
    sys1 = read_polaris_pdb(filein, **kwargs)
    write_pdb(sys1, open(fileout, 'w'))
    # Verify
    sys2 = read_pdb(open(fileout))
    return sys1, sys2
