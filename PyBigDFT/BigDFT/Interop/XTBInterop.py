"""
This module contains some wrappers for using XTB to perform optimizationsj.
with BigDFT.

https://wiki.fysik.dtu.dk/ase/
"""
from BigDFT.Calculators import Runner
from futile.Utils import write as safe_print


class XTBCalculator(Runner):
    """
    A calculator which can drive simulations using the XTB program.
    """
    import os

    def __init__(self, omp=os.environ.get('OMP_NUM_THREADS', '1'),
                 dry_run=False, skip=False, verbose=True):
        # Use the initialization from the Runner class (so all options inside
        # __global_options)
        Runner.__init__(self, omp=str(omp), dry_run=dry_run, skip=skip,
                        verbose=verbose)
        # Build the command setting the number of omp threads
        self.command = 'xtb'
        safe_print(
            'Initialize a Calculator with OMP_NUM_THREADS=%s and command %s' %
            (self._global_options['omp'], self.command))

    def pre_processing(self):
        """
        Process local run dictionary to create the input directory and identify
        the command to be passed

        Returns:
            :py:class:`dict`: dictionary containing the command to be passed to
            :meth:`process_run`
        """
        self._ensure_run_directory()
        sys = self.run_options["sys"]

        # Write out the geometry file
        with open(self._get_inputfilename(), "w") as ofile:
            ofile.write("$coord\n")
            for fragid, frag in sys.items():
                for at in frag:
                    pos = at.get_position("bohr")
                    ofile.write("\t")
                    ofile.write(str(pos[0]) + " ")
                    ofile.write(str(pos[1]) + " ")
                    ofile.write(str(pos[2]) + " ")
                    ofile.write(at.sym.lower() + "\n")
            ofile.write("$end\n")

            constr = self.run_options.get("constraints", None)
            if constr:
                self._set_constraints(constr, ofile)

            ofile.write("$write\n")
            ofile.write("\tjson=True\n")
            ofile.write("$end\n")

        return {'command': self._get_command()}

    def process_run(self, command):
        """
        Run the xtb executable.
        """
        from os import environ, system
        # Set the number of omp threads only if the variable is not present
        # in the environment
        if 'OMP_NUM_THREADS' not in environ:
            environ['OMP_NUM_THREADS'] = self.run_options['omp']
        if 'MKL_NUM_THREADS' not in environ:
            environ['OMP_NUM_THREADS'] = self.run_options['omp']

        if self.run_options['verbose']:
            if self.run_dir != '.':
                safe_print('Run directory', self.run_dir)
            safe_print('Executing command: ', command)

        # Run the command
        system("cd " + self.run_dir + "; " + command)

        return {'logname': self._get_logname(True)}

    def post_processing(self, logname, command):
        """
        Post processing the calculation.

        Returns:
            (BigDFT.Interop.XTBInterop.XTBLogfile): a representation of the
            logfile.
        """
        try:
            return XTBLogfile(logname)
        except IOError:
            raise ValueError("The logfile (", logname, ") does not exist.")

    def get_optimized_geometry(self):
        """
        Extract the optimized geometry from a finished calculation.

        Returns:
          (BigDFT.Systems.System): a system with the new geometry.
        """
        from BigDFT.Atoms import Atom
        from BigDFT.Fragments import Fragment
        from BigDFT.Systems import System
        from os.path import join
        from copy import deepcopy
        fname = self.run_options.get("name", "xtbrun") + ".xtbopt.tmol"
        run_dir = self.run_options.get('run_dir', '.')

        # Read the tmol file
        atlist = []
        with open(join(run_dir, fname)) as ifile:
            for line in ifile:
                split = line.split()
                if "$" in line:
                    continue
                pos = [float(x) for x in split[:3]]
                sym = split[3].upper()
                atlist.append(Atom(sym=sym, r=pos, units="bohr"))

        # Map to fragments
        sys = self.run_options["sys"]
        optsys = System()
        i = 0
        for fragid, frag in sys.items():
            optsys[fragid] = Fragment()
            for at in frag:
                updated = deepcopy(at)
                updated.set_position(atlist[i].get_position())
                optsys[fragid] += Fragment([updated])
                i += 1

        return optsys

    def _ensure_run_directory(self):
        from futile.Utils import ensure_dir
        run_dir = self.run_options.get('run_dir', '.')
        # Create the run_dir if not exist
        if ensure_dir(run_dir) and self.run_options['verbose']:
            safe_print("Create the sub-directory '%s'" % run_dir)

        self.run_dir = run_dir

    def _get_command(self):
        from copy import deepcopy

        command = self.command
        command += " " + self.run_options.get('name', 'input') + ".tmol"

        # Check if it is a dry run
        if self.run_options['dry_run']:
            return command + " --define"

        options = deepcopy(self.run_options)

        # Adjust the command line with options
        name = self.run_options.get("name", "xtbrun")
        command += " --namespace " + name

        if options.get("opt", False):
            command += " --opt"
            options.pop("opt")
        if options.get("gfnff", False):
            command += " --gfnff"
            options.pop("gfnff")
        if "uhf" in options:
            command += " --uhf " + options.pop("uhf")

        command += " > " + self._get_logname(False)

        return command

    def _get_logname(self, full):
        from os.path import join
        name = self.run_options.get("name", "xtbrun") + ".log"
        if full:
            run_dir = self.run_options.get('run_dir', '.')
            return join(run_dir, name)
        else:
            return name

    def _get_inputfilename(self):
        from os.path import join
        name = self.run_options.get('name', '')
        run_dir = self.run_options.get('run_dir', '.')
        input_file = name + '.tmol' if name else 'input.tmol'
        return join(run_dir, input_file)

    def _set_constraints(self, constr, ofile):
        clist = []
        i = 1
        for fragid, frag in constr.items():
            for at in frag:
                if at:
                    clist.append(i)
                i += 1

        if len(clist) > 0:
            ofile.write("$fix\n")
            ofile.write("  atoms: " + ",".join([str(x) for x in clist]) + "\n")
            ofile.write("$end\n")


class XTBLogfile():
    def __init__(self, fname):
        with open(fname) as ifile:
            self.log = "".join(ifile)

    @property
    def energy(self):
        """
        The total energy of the system.
        """
        for line in self.log.split("\n"):
            if "| TOTAL ENERGY " in line:
                return line.split()[3]
        else:
            raise ValueError("Total energy not available")

    @property
    def gradient_norm(self):
        """
        The total gradient of the system.
        """
        for line in self.log.split("\n"):
            if "| GRADIENT NORM " in line:
                return line.split()[3]
        else:
            raise ValueError("Gradient not available")

    @property
    def homo_lumo_gap(self):
        """
        The homo lumo gap of the system.
        """
        for line in self.log.split("\n"):
            if "| HOMO-LUMO GAP " in line:
                return line.split()[3]
        else:
            raise ValueError("Gap not available")


def _example():
    """Example of using XTB interoperability"""
    from BigDFT.IO import XYZReader
    from BigDFT.Systems import System
    from BigDFT.Fragments import Fragment
    from os.path import join
    from copy import deepcopy

    # Create a system.
    reader = XYZReader(join("Database", "XYZs", "Ar.xyz"))
    fsys = System()
    fsys["FRA:1"] = Fragment(xyzfile=reader)
    fsys["FRA:2"] = deepcopy(fsys["FRA:1"])
    fsys["FRA:2"].translate([-2, 0, 0])

    # Create a calculator.
    code = XTBCalculator()
    log = code.run(sys=fsys, name="test")

    # Print some values.
    print(log.energy)
    print(log.gradient_norm)
    print(log.homo_lumo_gap)

    # Geometry optimization.
    log = code.run(sys=fsys, name="opt", opt=True)
    sys2 = code.get_optimized_geometry()

    # Recompute.
    log = code.run(sys=sys2, name="opt2")
    print(log.energy)
    print(log.gradient_norm)
    print(log.homo_lumo_gap)


if __name__ == "__main__":
    _example()
