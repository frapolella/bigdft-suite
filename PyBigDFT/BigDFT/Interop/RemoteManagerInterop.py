"""
This module contains the definition of parser for computers which
guarantee full interoperability with remotemanager API and
commodity functions which are used on the context of PyBigDFT.
"""


def computerparser(resources):
    heuristics_opt = ['cores_per_node', 'mpi', 'nodes']


    def pragma_line(pragma, flag, value):
        if flag.endswith('='):
            return ' '.join([pragma, flag + value])
        else:
            return ' '.join([pragma, flag, value])

    def submission_nodes(kwargs):
        # create the information required for the compute nodes
        ncores = kwargs['cores_per_node'].value
        allval = [k in kwargs for k in ['omp', 'mpi', 'nodes']]
        if not all(allval):
            return []
        nomp = kwargs['omp'].value
        nmpi = kwargs['mpi'].value
        nnodes = kwargs['nodes'].value
        mpif = kwargs['mpi'].flag
        nodesf = kwargs['nodes'].flag
        if nmpi is None:
            nmpi = int(ncores/nomp)*nnodes
        if nnodes is None:
            nnodes = int((nmpi*nomp-1) / ncores)+1
        assert nnodes*ncores >= nomp*nmpi, 'Overpopulated nodes are not allowed in computerparser, check omp and mpi'
        options = [pragma_line(pg, mpif, str(nmpi)),
                   pragma_line(pg, nodesf, str(nnodes))]


    def prologue(header=None, pragma=None, **kwargs):
        pg = '#SBATCH' if pragma is None else str(pragma.value)
        if pg == '':  #no pragma, it means no prologue
            return [str(header.value)] if header else []

        assert 'cores_per_node' in kwargs, 'The variable "cores_per_node" should be fixed and set for a computerparser'
        options = submission_nodes(kwargs)

        # then create the remaining part of script body
        for opt, value in kwargs.items():
            if not value or (opt in heuristics_opt):
                continue
            strvalue = str(value.value)
            start = strvalue.find("<")
            end = strvalue.find(">")
            if start != -1 and end != -1:
              key = strvalue[start+1:end]
              val = kwargs[key].value  #should be present
              strvalue = strvalue.replace('<'+key+'>',val)
            options.append(pragma_line(pg, value.flag, strvalue))

        return ([str(header.value)] if header else []) + options

    def special(name):
        return ['pre_'+name, name, 'post_'+name]
    
    def items(spec, key):
        if key in spec:
            its=spec[key]
            if its:
                return its.value
            else:
                return []
        else:
            return []      
    
    def actions(name, base, spec):
        pre, body, post = [items(spec, k)
                           for k in special(name)]
        mods = [action for action in pre]
        mods += [base+' '+mod for mod in body]
        mods += [action for action in post]
        return mods
            
    def modules(**kwargs):
        return actions('load', 'module load', kwargs)

    def epilogue(setenv='export', **kwargs):
        return actions('export', setenv, kwargs)
    
    # Remove the non-prologue informaton from the resources
    body = {k: resources.pop(k)
            for k in special('load') + special('export')
            if k in resources}
    
    return prologue(**resources) + modules(**body) + epilogue(**body)


def computer_spec_load(computer_spec,spc):
    import yaml
    dt = yaml.load(spc, Loader=yaml.Loader)
    if dt is None:
        return
    for k,v in dt.items():
        if isinstance(v, dict):
            computer_spec.setdefault(k,{}).update(v)
        elif isinstance(v,list):
            computer_spec.setdefault(k,[]).extend(v)
        else:
            computer_spec[k] = v
    return computer_spec

def computer_from_specs(specs, **kwargs):
    from remotemanager.connection.computers.base import BaseComputer
    from functools import partial
    computer_spec={"resource_parser": computerparser}
    base_spec="""
optional_resources:
  pragma: pragma
  export: export
  load: load
  pre_load: pre_load
  pre_export: pre_export
  post_load: post_load
  post_export: post_export
  header: header
  setenv: setenv
"""
    for spc in [base_spec] + specs:
        computer_spec_load(computer_spec, spc)
    computer_spec.update(**kwargs)

    return partial(BaseComputer.from_dict,spec=computer_spec)

compilation_frontend="""
 resources:
   prefix: PREFIX=
   sourcedir: SOURCEDIR=
 optional_resources:
   builder: BUILDER=
   python: PYTHON=
   rcfile: RCFILE=
   action: ACTION=
 optional_defaults:
   rcfile: buildrc
   action: '"buildone -f PyBigDFT"'
   builder: $SOURCEDIR/bundler/jhbuild.py
   python: python3
   pragma: export
   post_export:
     - $PYTHON $BUILDER -f $RCFILE $ACTION 1>compile_stdout 2>compile_stderr
"""

def code_compiler(url, **kwargs):
    from remotemanager import Dataset
    from os.path import basename

    def compile():
        return 0

    if 'rcfile' in kwargs:
        rcfile = kwargs.pop('rcfile')
        extra_send = {'extra_files_send': [rcfile]}
        extra_rcfile = {'rcfile': basename(rcfile)}
    else:
        extra_send = {}
        extra_rcfile = {}

    ds=Dataset(compile, url=url, name='compile_code_rm',
               local_dir='compile',  
               extra_files_recv=['compile_stdout', 'compile_stderr'],
               **extra_send)

    remote_dir = kwargs['prefix'] + '/../'
    ds.append_run(remote_dir=remote_dir, **extra_rcfile, **kwargs)

    return ds


#### Computer specifications

### Irene TGCC

ccrt_options="""
 resources:
   omp: -c
   time: -t
   project: -A
 required_or:
    - mpi: -n
      nodes: -N
 optional_resources:
   jobname: -r
   queue: -q
   filesystem: -m
   output: -o
   error: -e
 optional_defaults:
   jobname: job
   output: <jobname>.o
   error: <jobname>.e
   filesystem: work,scratch
   pragma: "#MSUB"
   pre_export:
    - "set -x" 
    - "cd $BRIDGE_MSUB_PWD"
 submitter: ccc_msub
"""

irene_spec="""
 optional_resources:
   cores_per_node: cores_per_node
 optional_defaults:
   cores_per_node: 128
 host: irene
"""

##### Environment commands

oneapi_modules = """
pre_load:
    - module purge
load:
    - inteloneapi/23.1.0
    - mpi/intelmpi/23.1.0 
    - python3
    - cmake
    - mkl/23.1.0
"""

gnu_modules = """
pre_load:
    - module purge
load:
   - gnu/8.3.0
   - mpi/openmpi/4.0.5
   - mkl
   - python3
   - cmake
   - hdf5/1.8.20
"""

irene_oneapi="""
queue: rome
post_export:
    - "source $PREFIX/bin/bigdftvars.sh"
export:
    - PREFIX=/ccc/work/cont003/drf/genovesl/binaries/1.9.4-oneapi2/install
    - MKL_DEBUG_CPU_TYPE=5
    - BIGDFT_MPIRUN=ccc_mprun
    - FUTILE_PROFILING_DEPTH=0
    - OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
""" + oneapi_modules

irene_gnu = """
queue: rome
post_export:
    - "source $PREFIX/bin/bigdftvars.sh"
export:
    - PREFIX=/ccc/work/cont003/drf/genovesl/binaries/bigdft-gnu-1.9.4-2/install
    - OMPI_MCA_orte_base_help_aggregate=0
    - OMPI_MCA_coll="^ghc,tuned"
    - MKL_DEBUG_CPU_TYPE=5
    - BIGDFT_MPIRUN=ccc_mprun
    - FUTILE_PROFILING_DEPTH=0
    - OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
""" + gnu_modules

import yaml 
code_compilation = yaml.load(compile_code,Loader=yaml.Loader)
gnu_env = yaml.load(gnu_modules,Loader=yaml.Loader)
oneapi_env = yaml.load(oneapi_modules,Loader=yaml.Loader)

irene = computer_from_specs([ccrt_options, irene_spec])
irene_frontend = computer_from_specs([compilation_frontend, irene_spec],**code_compilation)


gnu_compilation = yaml.load(irene_gnu,Loader=yaml.Loader)
intel_compilation = yaml.load(irene_oneapi,Loader=yaml.Loader)




#irene.update_resources(project='spe00042',**intel_compilation)


