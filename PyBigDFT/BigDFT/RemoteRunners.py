"""
This module wraps the classes and functions you will need if you want to run
PyBigDFT operations on a remote machine.
"""


def bind_closure(f, **kwargs):
    """
    Given a function and its named arguments, this routine binds that as
    a lexical context for a closure which is returned.
    """
    return lambda: f(**kwargs)


class RemoteRunner():
    """
    This class can be used to run python functions on a remote machine. This
    class should not be used as is. Instead, you need to inherit from it, and
    define the following function: `make run`.

    A database file is stored locally which keeps tracks of jobs you have
    submitted. In this way, if you close your notebook/script and re-run it,
    jobs won't be resubmitted.

    url (str): the url you would use to ssh into that remote machine.
    remote_dir (str): the full, absolute path to the work directory on
      the remote machine.
    database (str): the name of the database file to store locally.
    skip (bool): if true, we perform a lazy calculation.
    submitter (str): the command used for running the calculation (bash, qsub,
      etc).
    """
    def __init__(self, url, remote_dir, database, skip=False,
                 submitter="bash"):
        self.url = url
        self.remote_dir = remote_dir
        self.submitter = submitter
        self.skip = skip
        self.database_file = database
        self.database = self._construct_database(database)
        # Because we will get None if the set is empty.
        if self.database is None:
            self.database = []

    def run(self, function, name, force=False, run_dir=".",
            make_script_args={}, submitter_args=""):
        """
        Run a python function on a remote machine. This will launch
        the job asynchronously.

        function (function): the function to run.
        name (str): a unique name for this job.
        run_dir (str): the name of a scratch directory to work in.
        make_script_args (dict): any extra args that should be passed to the
          `make_script` command.
        submitter_args (str): any extra arguments you want to pass to the
          submission command.
        """
        from os.path import join
        from os import system
        from warnings import warn

        # Check lazy calculation
        if self.skip:
            if self.is_finished(name, run_dir):
                return

        # Check the database.
        if not force:
            if self._check_database(name):
                warn(str((name, run_dir)) + " already running", UserWarning)
                return
        self._register_database(name)

        # Write the files
        self._ensure_dir(run_dir)
        self._serialize(function, name, run_dir)
        self._make_run(name, run_dir)
        self._make_steps(name, run_dir, submitter_args)

        scr = self.make_script(name, **make_script_args)
        with open(join(run_dir, name + "-run.sh"), "w") as ofile:
            ofile.write(scr)

        # Sync Forward
        self._sync_forward(name + "-serialize.dill", run_dir)
        self._sync_forward(name + "-run.py", run_dir)
        self._sync_forward(name + "-run.sh", run_dir)

        # Remote Run
        system("cat " + join(run_dir, name+"-steps.sh") + " | ssh " + self.url)

    def is_finished(self, name, run_dir="."):
        """
        Check if the remote calculation has finished.

        Args:
            name (str): the name of the calculation that was run.
        """
        from subprocess import check_output, CalledProcessError
        from os.path import join

        try:
            check_output(["ssh", self.url, "ls", join(self.remote_dir, run_dir,
                                                      name + "-result.dill")])
            return True
        except CalledProcessError:
            return False

    def block_all(self, names, run_dir="."):
        """
        Block until all of the calculations in a list are completed.

        Args:
            names (list): a list of calculation names.
            run_dir (str): the directory the calculations were run in.

        Returns:
            A dictionary mapping names to results.
        """
        from time import sleep
        results = {}
        while any([x not in results for x in names]):
            for n in names:
                if n in results:
                    continue
                if self.is_finished(n, run_dir):
                    results[n] = self.get_results(n, run_dir)
            sleep(5.0)

        return results

    def get_results(self, name, run_dir="."):
        """
        Get the results of a calculation locally.

        name (str): the name of the calculation that was run.
        run_dir (str): the work directory.

        Returns:
          Whatever object that was created remotely.
        """
        from os import system
        from os.path import join

        if not self.is_finished(name, run_dir):
            raise ValueError("Calculation not completed yet")

        # Sync Back
        system("rsync -auv " + self.url + ":" +
               join(self.remote_dir, run_dir, name + "-result.dill") + " " +
               run_dir + "/")

        # Clear the database
        self._remove_database_entry(name)

        # Read results
        return self._read_results(name, run_dir)

    def _check_database(self, name):
        if name in self.database:
            return True

    def _register_database(self, name):
        if name not in self.database:
            self.database.append(name)
            self._write_database()

    def _construct_database(self, name):
        from yaml import load, dump, Loader
        try:
            with open(name, "r") as ifile:
                return load(ifile, Loader=Loader)
        except FileNotFoundError:
            return []

    def _remove_database_entry(self, name):
        if name in self.database:
            self.database.remove(name)
        self._write_database()

    def _write_database(self):
        from yaml import dump
        # Update the file
        with open(self.database_file, "w") as ofile:
            dump(self.database, ofile)

    def _ensure_dir(self, run_dir):
        from os import mkdir, system
        from os.path import join

        # Ensure locally
        try:
            mkdir(run_dir)
        except FileExistsError:
            pass

        # Ensure remotely
        system("ssh " + self.url + " mkdir -p " +
               join(self.remote_dir, run_dir))

    def _sync_forward(self, name, run_dir):
        from os import system
        from os.path import join
        system("rsync -auv " + join(run_dir, name) + " " +
               self.url + ":" + join(self.remote_dir, run_dir, name))

    def _serialize(self, function, name, run_dir):
        from os.path import join
        from dill import dump
        with open(join(run_dir, name + "-serialize.dill"), "wb") as ofile:
            dump(function, ofile, recurse=False)

    def _make_run(self, name, run_dir):
        from os.path import join
        pscript = "# Run the serialized script\n"
        pscript += "from dill import load, dump\n"
        pscript += "with open('" + name + "-serialize.dill', \"rb\")"
        pscript += " as ifile:\n"
        pscript += "    fun = load(ifile)\n"
        pscript += "result = fun()\n"
        pscript += "with open('" + name + "-result.dill', \"wb\") as ofile:\n"
        pscript += "    dump(result, ofile)\n"

        with open(join(run_dir, name+"-run.py"), "w") as ofile:
            ofile.write(pscript)

    def make_script(self, name, **kwargs):
        """
        This function should be overloaded. In here you need to create a string
        which is the set of commands to be run. It should end with a call
        to python name-run.py, where name is the name argument above. You
        might need to change the name of the python executable, run various

        Example:
            scr += 'eval "$(conda shell.bash hook)"\n'
            scr += "conda activate bigdft\n"
            scr += "source ~/binaries/base/install/bin/bigdftvars.sh\n"
            scr += "python " + name + "-run.py" + "\n"
            return scr

        Args:
            name (str):
        Returns:
            (str): a string which is the text of the jobscript to submit.
        """
        raise NotImplementedError()

    def _make_steps(self, name, run_dir, submitter_args):
        from os.path import join
        steps = "cd " + self.remote_dir + "\n"
        steps += "cd " + run_dir + "\n"
        steps += self.submitter + " " + submitter_args + " " + \
                 name + "-run.sh\n"
        with open(join(run_dir, name + "-steps.sh"), "w") as ofile:
            ofile.write(steps)

    def _read_results(self, name, run_dir):
        from dill import load
        from os.path import join
        with open(join(run_dir, name + "-result.dill"), "rb") as ifile:
            res = load(ifile)
        return res
