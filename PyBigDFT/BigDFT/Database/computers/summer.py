import os
import math
import yaml
import logging
from BigDFT.RemoteRunnerUtils import CallableAttrDict
from BigDFT.URL import URL

# create and link logger
module_logger = logging.getLogger(__name__)
# some long string that won't be accidentally entered
filler = 'summerscript_defaultvalue'
summer_spec = f"""
name: {filler}
mpi: {filler}
omp: {filler}
number_of_nodes: {filler}
time: {filler}
project: {filler}
queue: short
sourcepath: {filler}
modules:
   - icc
   - impi
   - mkl/18
   - python/anaconda3
submitter: qsub
max_per_node: 128
omp_thread_limit: -1  # set +ve to limit the OMP threading
extra_lines: []
mpirun_path: /work/e572/e572/shared/openmpi/bin/
mpi_command_line: ''
"""


def safe_divide(a, b):
    """
    always-fit division. Rounds up after division, always returns > 1
    """
    r = math.ceil(a / b)
    return max(r, 1)


class SummerScriptPrologue(CallableAttrDict):
    def __str__(self):
        if self.max_per_node > 40:
            raise ValueError('max_per_node is greater than the number '
                             'of physical cores available (40)')

        if self.number_of_nodes == filler:
            nodes = safe_divide(self.omp * self.mpi, self.max_per_node)
        else:
            nodes = self.number_of_nodes
        omp = self.omp
        self.tpn = safe_divide(self.mpi, nodes)

        shebang = "#!/bin/bash"
        pragma = "#PBS"
        options = [('-N', self.name),
                   ('-q', self.queue)]
        resources = f'#PBS -l nodes={nodes}:ppn={omp},walltime={self.time}'
        prologue = '\n'.join([shebang] +
                             [f'{pragma} {opt}= {str(val)}'
                              for opt, val in options] +
                             [resources])
        return prologue


class SummerScript(CallableAttrDict):

    def __str__(self):
        tlim = self.omp_thread_limit
        threads = tlim if tlim > 0 else self.omp
        prologue = SummerScriptPrologue(self)

        if self.sourcepath == filler:
            sourcepath = '$HOME/build/bigdft/bigdftvars.sh'
        else:
            sourcepath = self.sourcepath

        text = ''
        run = 'mpirun'

        text += '\n'.join(['module load ' + str(mod) for mod in self.modules])
        text += f'\nexport OMP_NUM_THREADS={threads}'

        text += f"""
source {sourcepath}
export BIGDFT_MPIRUN='{run}'
export FUTILE_PROFILING_DEPTH=0
"""
        for line in self.extra_lines:
            text += line
        return '\n'.join([prologue(), text])

    @property
    def missing(self):
        """
        return non-updated arguments
        """
        missing = [k for k, v in self.items() if v == str(filler)]
        SummerScript._logger.debug(f'missing arguments: {missing}')
        return missing

    @property
    def valid(self):
        valid = len(self.missing) == 0
        SummerScript._logger.debug(f'checking if script is valid: {valid}')
        return valid


submission_script = SummerScript(yaml.load(summer_spec, Loader=yaml.Loader))
openmpi_spec = yaml.safe_load(summer_spec)
openmpi_spec['openmpi'] = True
openmpi_submission_script = SummerScript(openmpi_spec)
url = URL()
