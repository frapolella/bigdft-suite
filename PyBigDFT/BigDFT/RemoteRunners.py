"""
This module wraps the classes and functions you will need if you want to run
PyBigDFT operations on a remote machine.
"""

VERBOSE = True


def _bind_closure(f, **kwargs):
    """
    Given a function and its named arguments, this routine binds that as
    a lexical context for a closure which is returned.
    """
    return lambda: f(**kwargs)


def _system(cmd):
        from os import system
        if VERBOSE:
            print (cmd)
        system(cmd)


class RemoteFunction():
    """Serialize and execute remotely a python function.

    With this class we serilize and execute a python function
    on a remote filesystem. This filesystem may be a remote computer
    or a different directory of the local machine.

    Such class is useful to be employed in runners which needs to be executed
    outside of the current framework, butfor which the result is needed to
    continue the processing of the data.

    Args:
        name (str): the name of the remote function
        function (func): the python function to be serialized.
            The return value of the function should be an object for which
            a relatively light-weight serialization is possible.
        **kwargs:  keyword arguments of the function.
            The arguments of the function should be serializable without
            the requirement of too much disk space.
    """
    def __init__(self, name, function, **kwargs):
        self.name = name
        self.function = _bind_closure(f=function, **kwargs)

    def _serialize(self, run_dir):
        from os.path import join
        from dill import dump
        serializedfile = join(run_dir, self.name + "-serialize.dill")
        with open(serializedfile, "wb") as ofile:
            dump(self.function, ofile, recurse=False)
        return self.name + "-serialize.dill"

    def _make_run(self, run_dir):
        from os.path import join
        pscript = "# Run the serialized script\n"
        pscript += "from dill import load, dump\n"
        pscript += "with open('" + self.name + "-serialize.dill', \"rb\")"
        pscript += " as ifile:\n"
        pscript += "    fun = load(ifile)\n"
        pscript += "result = fun()\n"
        pscript += "with open('" + self.name + "-result.dill', \"wb\") as ofile:\n"
        pscript += "    dump(result, ofile)\n"
        runfile = join(run_dir, self.name+"-run.py")
        with open(runfile, "w") as ofile:
            ofile.write(pscript)
        return self.name+"-run.py"

    def _sync_forward(self, src, dest):
        from os.path import join
        if self.no_ssh:
            _system(self.rsync + ' ' + src + " " + dest)
        else:
            _system(self.rsync + ' ' + src + " " + self.url + ":" + dest)

    def _read_results(self, run_dir):
        from dill import load
        from os.path import join
        with open(join(run_dir, self.name + "-result.dill"), "rb") as ifile:
            res = load(ifile)
        return res

    def prepare_files_to_send(self):
        """List of files that will have to be sent.

        Args:
            run_dir (str): local directory in which the files will be prepared

        Returns:
            list: files which will be sent
        """
        run_dir = self.local_directory
        serialized = self._serialize(run_dir)
        runfile = self._make_run(run_dir)
        self.main_runfile = runfile
        return [serialized, runfile]

    def send_to(self, dest, src, url='localhost', rsync = 'rsync -auv'):
        """Assign the remote filesystem to which the class should run.

        With this function, the relevant serialized files should be sent,
        via the rsync protocol (or equivalent) into the remote directory
        which will then be employed to run the function.

        Args:
            dest (str): remote_directory of the destination filesystem.
                The directory should exist and write permission should
                be granted.
            src (str): local directory to prepare the IO files to send.
                The directory should exist and write permission should
                be granted.
            url (str): the remote url to connect to.
            rsync (str): rsync command to synchronize the serialized result.
        """
        from os.path import join
        self.local_directory = src
        self.remote_directory = dest
        self.url = url
        self.no_ssh = url == 'localhost'  # this may need changes for tunnels
        self.rsync = rsync
        files = self.prepare_files_to_send()
        for f in files:
            self._sync_forward(src=join(self.local_directory,f),
                               dest=join(self.remote_directory, f))

    def call(self, remotely=True, remote_cwd=False, submitter='python',
             ssh='ssh'):
        """Provides the command to execute the function.

        Args:
            remotely (bool): invoke the function from local machine.
                employ ssh protocol to perform the call.
            remote_cwd (bool): True if our CWD is already the remote_dir to
                which the function has been sent. False otherwise.
                Automatically set to False if remotely is True.
            submitter (str): the interpreter to be invoked.
            ssh (str): the ssh interpreter to be employed.

        Returns:
            str: the string command to be executed.
        """
        from os.path import join
        command = submitter + ' ' + self.main_runfile
        if not remotely or not remote_cwd:
            command = 'cd '+self.remote_directory + ' && ' + command
        if remotely and not self.no_ssh:
            self.ssh = ssh
            command = ssh + ' ' + command
        return command

    def is_finished(self, remotely=True):
        """
        Check if the function has been executed.

        Args:
            remotely (bool): control the presence of the result on the remote
                filesystem

        Return:
            bool: True if ready, False otherwise.
        """
        from subprocess import check_output, CalledProcessError
        from os.path import join

        remotefile = self.name + "-result.dill"

        if remotely:
            remotefile = join(self.remote_directory, remotefile)
        else:
            remotefile = join(self.local_directory, remotefile)
        try:
            if self.no_ssh or not remotely:
                check_output(["ls", remotefile])
            else:
                check_output([self.ssh, self.url, "ls", remotefile])
            return True
        except CalledProcessError:
            return False

    def fetch_result(self):
        """Get the results of a calculation locally.

        Returns:
            The object returned by the original function
        """
        from os.path import join

        if not self.is_finished():
            raise ValueError("Calculation not completed yet")

        # Sync Back
        if self.no_ssh and self.local_directory == self.remote_directory:
            pass
        else:
            _system(self.rsync + ' ' + \
                    join(self.remote_directory, self.name + "-result.dill") + \
                    " " + self.local_directory + "/")
        # Read results
        return self._read_results(self.local_directory)


def _make_steps(name, run_dir, remote_dir, submitter):
    from os.path import join
    steps = "cd " + remote_dir + "\n"
    steps += "cd " + run_dir + "\n"
    steps += submitter + " " + name + "-run.sh\n"
    with open(join(run_dir, name + "-steps.sh"), "w") as ofile:
        ofile.write(steps)





class RemoteRunner():
    """
    This class can be used to run python functions on a remote machine. This
    class should not be used as is. Instead, you need to inherit from it, and
    define the following function: `make_script`.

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
    ssh = 'ssh '
    rsync = 'rsync -auv '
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
        if self.url not in ['', 'localhost']:
            self.connection_command = self.ssh + self.url
            self.rsync_command = self.rsync + self.url + ":"
        else:
            self.connection_command = ''
            self.rsync_command = self.rsync

    def run(self, function, kwargs, name, force=False, run_dir=".",
            make_script_args={}, submitter_args=""):
        """
        Run a python function on a remote machine. This will launch
        the job asynchronously.

        function (function): the function to run.
        kwargs (dict): keyword arguments to be passed to the function
        name (str): a unique name for this job.
        run_dir (str): the name of a scratch directory to work in.
        make_script_args (dict): any extra args that should be passed to the
          `make_script` command.
        submitter_args (str): any extra arguments you want to pass to the
          submission command.
        """
        from os.path import join
        from warnings import warn

        # Check lazy calculation
        if self.skip:
            if self.is_finished(name, run_dir):
                return

        # Check the database.
        if not force:
            if self._check_database(name):
                warn(str((name, run_dir)) + " already submitted", UserWarning)
                return

        # create the function to bind
        bind_function = bind_closure(f=function, **kwargs)

        # Write the files
        self._ensure_dir(run_dir)
        self._serialize(bind_function, name, run_dir)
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
        if self.connection_command != '':
            self._system("cat " + join(run_dir, name+"-steps.sh") +\
                         " | "+ self.connection_command)
        else:
            self._system("sh "+ join(run_dir, name+"-steps.sh") + ' & ')

        # then register database if everything OK
        self._register_database(name)

    def is_finished(self, name, run_dir="."):
        """
        Check if the remote calculation has finished.

        Args:
            name (str): the name of the calculation that was run.
        """
        from subprocess import check_output, CalledProcessError
        from os.path import join

        try:
            if self.connection_command != '':
                check_output([self.ssh, self.url, "ls",
                              join(self.remote_dir, run_dir,
                              name + "-result.dill")])
            else:
                check_output(["ls", join(self.remote_dir, run_dir,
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
        from os.path import join

        if not self.is_finished(name, run_dir):
            raise ValueError("Calculation not completed yet")

        # Sync Back
        self._system(self.rsync_command +
                     join(self.remote_dir, run_dir, name + "-result.dill") + " " +
                     run_dir + "/")

        # Clear the database
        # self._remove_database_entry(name)

        # Read results
        return self._read_results(name, run_dir)

    def _check_database(self, name):
        return name in self.database

    def _register_database(self, name):
        if name not in self.database:
            self.database.append(name)
            self._write_database()

    def _construct_database(self, name):
        from yaml import load, Loader
        try:
            with open(name, "r") as ifile:
                return load(ifile, Loader=Loader)
        except FileNotFoundError:
            return []

    def clean_database(self):
        """Remove the database information."""
        for name in list(self.database):
            self._remove_database_entry(name)

    def _remove_database_entry(self, name):
        if name in self.database:
            self.database.remove(name)
        self._write_database()

    def _write_database(self):
        from yaml import dump
        # Update the file
        with open(self.database_file, "w") as ofile:
            dump(self.database, ofile)

    def _system(self, cmd):
        from os import system
        print (cmd)
        system(cmd)

    def _ensure_dir(self, run_dir):
        from os import mkdir
        from os.path import join

        # Ensure locally
        try:
            mkdir(run_dir)
        except FileExistsError:
            pass

        # Ensure remotely
        self._system(self.connection_command + " mkdir -p " +
                     join(self.remote_dir, run_dir))

    def _sync_forward(self, name, run_dir):
        from os.path import join
        if self.connection_command != '':
            self._system(self.rsync + join(run_dir, name) + " " +
                         self.url + ":" + join(self.remote_dir, run_dir, name))
        else:
            self._system(self.rsync + join(run_dir, name) + " " +
                         join(self.remote_dir, run_dir, name))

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


# class ScriptRunner(Runner):
#     """
#     This class can be used to run python functions on a remote machine. This
#     class should not be used as is. Instead, you need to inherit from it, and
#     define the following function: `make_script`.
#
#     A database file is stored locally which keeps tracks of jobs you have
#     submitted. In this way, if you close your notebook/script and re-run it,
#     jobs won't be resubmitted.
#
#     url (str): the url you would use to ssh into that remote machine.
#     remote_dir (str): the full, absolute path to the work directory on
#       the remote machine.
#     database (str): the name of the database file to store locally.
#     skip (bool): if true, we perform a lazy calculation.
#     submitter (str): the command used for running the calculation (bash, qsub,
#       etc).
#     """
#     ssh = 'ssh '
#     rsync = 'rsync -auv '
#     def __init__(self, url, remote_dir, database, skip=False,
#                  submitter="bash"):
#         self.url = url
#         self.remote_dir = remote_dir
#         self.submitter = submitter
#         self.skip = skip
#         self.database_file = database
#         self.database = self._construct_database(database)
#         # Because we will get None if the set is empty.
#         if self.database is None:
#             self.database = []
#         if self.url not in ['', 'localhost']:
#             self.connection_commands = [self.ssh, self.url]
#             self.connection_command = self.ssh + self.url
#             self.rsync_command = self.rsync + self.url + ":"
#         else:
#             self.connection_commands = []
#             self.connection_command = ''
#             self.rsync_command = self.rsync
#
#     def _result_file(self, name):
#         name = name = self.get_global_option(name)
#         return self._result_location(name) + '-result.dill'
#
#     def _result_location(self, name):
#         from os.path import join
#         base_dir = self.get_global_option(remote_dir)
#         run_dir = self.get_global_option(run_dir)
#         return join(base_dir, run_dir, name)
#
#
#     def run(self, function, kwargs, name, force=False, run_dir=".",
#             make_script_args={}, submitter_args=""):
#         """
#         Run a python function on a remote machine. This will launch
#         the job asynchronously.
#
#         function (function): the function to run.
#         kwargs (dict): keyword arguments to be passed to the function
#         name (str): a unique name for this job.
#         run_dir (str): the name of a scratch directory to work in.
#         make_script_args (dict): any extra args that should be passed to the
#           `make_script` command.
#         submitter_args (str): any extra arguments you want to pass to the
#           submission command.
#         """
#         from os.path import join
#         from warnings import warn
#
#         # Check lazy calculation
#         if self.skip:
#             if self.is_finished(name, run_dir):
#                 return
#
#         # Check the database.
#         if not force:
#             if self._check_database(name):
#                 warn(str((name, run_dir)) + " already submitted", UserWarning)
#                 return
#
#         # create the function to bind
#         bind_function = bind_closure(f=function, **kwargs)
#
#         # Write the files
#         self._ensure_dir(run_dir)
#         _serialize(bind_function, name, run_dir)
#         _make_run(name, run_dir)
#         _make_steps(name, run_dir, remote_dir,
#                          self.submitter + ' ' + submitter_args)
#         scr = self.make_script(name, **make_script_args)
#         with open(join(run_dir, name + "-run.sh"), "w") as ofile:
#             ofile.write(scr)
#
#         # Sync Forward
#         self._sync_forward(name + "-serialize.dill", run_dir)
#         self._sync_forward(name + "-run.py", run_dir)
#         self._sync_forward(name + "-run.sh", run_dir)
#
#         # Remote Run
#         if self.connection_command != '':
#             self._system("cat " + join(run_dir, name+"-steps.sh") +\
#                          " | "+ self.connection_command)
#         else:
#             self._system("sh "+ join(run_dir, name+"-steps.sh") + ' & ')
#
#         # then register database if everything OK
#         self._register_database(name)
#
#     def is_finished(self, name, run_dir="."):
#         """
#         Check if the remote calculation has finished.
#
#         Args:
#             name (str): the name of the calculation that was run.
#         """
#         from subprocess import check_output, CalledProcessError
#
#         try:
#             check_output(self.connection_commands + ["ls",
#                                                      self._result_file(name)])
#             return True
#         except CalledProcessError:
#             return False
#
#     def block_all(self, names, run_dir="."):
#         """
#         Block until all of the calculations in a list are completed.
#
#         Args:
#             names (list): a list of calculation names.
#             run_dir (str): the directory the calculations were run in.
#
#         Returns:
#             A dictionary mapping names to results.
#         """
#         from time import sleep
#         results = {}
#         while any([x not in results for x in names]):
#             for n in names:
#                 if n in results:
#                     continue
#                 if self.is_finished(n, run_dir):
#                     results[n] = self.get_results(n, run_dir)
#             sleep(5.0)
#
#         return results
#
#     def get_results(self, name, run_dir="."):
#         """
#         Get the results of a calculation locally.
#
#         name (str): the name of the calculation that was run.
#         run_dir (str): the work directory.
#
#         Returns:
#           Whatever object that was created remotely.
#         """
#         from os.path import join
#
#         if not self.is_finished(name, run_dir):
#             raise ValueError("Calculation not completed yet")
#
#         # Sync Back
#         self._system(self.rsync_command + self._result_file(name) + " " +
#                      run_dir + "/")
#
#         # Read results
#         return self._read_results(name, run_dir)
#
#     def _check_database(self, name):
#         return name in self.database
#
#     def _register_database(self, name):
#         if name not in self.database:
#             self.database.append(name)
#             self._write_database()
#
#     def _construct_database(self, name):
#         from yaml import load, Loader
#         try:
#             with open(name, "r") as ifile:
#                 return load(ifile, Loader=Loader)
#         except FileNotFoundError:
#             return []
#
#     def clean_database(self):
#         """Remove the database information."""
#         for name in list(self.database):
#             self._remove_database_entry(name)
#
#     def _remove_database_entry(self, name):
#         if name in self.database:
#             self.database.remove(name)
#         self._write_database()
#
#     def _write_database(self):
#         from yaml import dump
#         # Update the file
#         with open(self.get_global_option('database_file'), "w") as ofile:
#             dump(self.database, ofile)
#
#     def _system(self, cmd):
#         from os import system
#         if self.get_global_option('verbose'):
#             print (cmd)
#         system(cmd)
#
#     def _ensure_dir(self, run_dir):
#         from os import mkdir
#         from os.path import join
#         # Ensure locally
#         try:
#             mkdir(run_dir)
#         except FileExistsError:
#             pass
#
#         # Ensure remotely
#         self._system(self.connection_command + " mkdir -p " +
#                      self._result_location(''))
#
#     def _sync_forward(self, name, run_dir):
#         from os.path import join
#         if self.connection_command != '':
#             self._system(self.rsync + join(run_dir, name) + " " +
#                          self.url + ":" + self._result_location(name))
#         else:
#             self._system(self.rsync + join(run_dir, name) + " " +
#                          self._result_location(name))
#
#     def make_script(self, name, **kwargs):
#         """
#         This function should be overloaded. In here you need to create a string
#         which is the set of commands to be run. It should end with a call
#         to python name-run.py, where name is the name argument above. You
#         might need to change the name of the python executable, run various
#
#         Example:
#             scr += 'eval "$(conda shell.bash hook)"\n'
#             scr += "conda activate bigdft\n"
#             scr += "source ~/binaries/base/install/bin/bigdftvars.sh\n"
#             scr += "python " + name + "-run.py" + "\n"
#             return scr
#
#         Args:
#             name (str):
#         Returns:
#             (str): a string which is the text of the jobscript to submit.
#         """
#         raise NotImplementedError()
#
#
#
#     def _make_steps(self, name, run_dir, submitter_args):
#         from os.path import join
#         steps = "cd " + self.remote_dir + "\n"
#         steps += "cd " + run_dir + "\n"
#         steps += self.submitter + " " + submitter_args + " " + \
#             name + "-run.sh\n"
#         with open(join(run_dir, name + "-steps.sh"), "w") as ofile:
#             ofile.write(steps)
#
#     def _read_results(self, name, run_dir):
#         from dill import load
#         from os.path import join
#         with open(join(run_dir, name + "-result.dill"), "rb") as ifile:
#             res = load(ifile)
#         return res
