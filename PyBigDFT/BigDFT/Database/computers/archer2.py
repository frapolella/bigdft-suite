import os

import yaml
import logging
from BigDFT.RemoteRunnerUtils import CallableAttrDict
from BigDFT.URL import URL

# create and link logger
module_logger = logging.getLogger(__name__)

# some long string that won't be accidentally entered
filler = 'archer2script_defaultvalue'

archer2_spec = f"""
name: {filler}
mpi: {filler}
omp: {filler}
time: {filler}
project: {filler}
qos: standard
partition: standard
modules:
   - cray-python
submitter: sbatch
"""


class Archer2ScriptPrologue(CallableAttrDict):
    def __str__(self):
        shebang = "#!/bin/bash"
        pragma = "#SBATCH"
        options = [('--job-name', self.name),
                   ('--nodes', self.mpi),  # TODO check the order
                   ('--cpus-per-task', self.omp),
                   ('--time', self.time),
                   ('--account', self.project),
                   ('--qos', self.qos),
                   ('--partition', self.partition),
                   ('--export', 'none')]
        prologue = '\n'.join([shebang] +
                             [f'{pragma} {opt}={str(val)}'
                              for opt, val in options])
        return prologue


class Archer2Script(CallableAttrDict):
    _logger = logging.getLogger(__name__ + '.Archer2Script')
    def __str__(self):
        prologue = Archer2ScriptPrologue(self)
        sourcepath = f'/work/{self.project}/{self.project}/' \
                     f'{os.environ["USER"]}/build/bigdft/bigdftvars.sh'
        text = '\n'.join(['module load ' + str(mod) for mod in self.modules] +
                         ['export OMP_NUM_THREADS=' + str(self.omp)])
        text += f"""
source {sourcepath}
export FUTILE_PROFILING_DEPTH=0
"""
        return '\n'.join([prologue(), text])
    
    @property
    def missing(self):
        """
        return non-updated arguments
        """
        missing = [k for k, v in self.items() if v == str(filler)]
            
        Archer2Script._logger.debug(f'missing arguments: {missing}')
        return missing
    
    @property
    def valid(self):
        valid = len(self.missing) == 0
        Archer2Script._logger.debug(f'checking if script is valid: {valid}')
        return valid


submission_script = Archer2Script(yaml.load(archer2_spec, Loader=yaml.Loader))

url = URL()
