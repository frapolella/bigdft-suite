#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys
import os
import jhbuild.environment as env
from functools import partial
import jhbuild.main
import jhbuild
if sys.version_info[0] == 2:
    import __builtin__ as builtins
else:
    import builtins

# USE_CHECKOUT_SRC = True

# if USE_CHECKOUT_SRC:
#    sys.path.insert(0, '/home/caliste/local/jhbuild')
#    pkgdatadir = None
#    datadir = None
#    import jhbuild
#    srcdir = os.path.abspath(os.path.join(os.path.dirname(jhbuild.__file__), '..'))
# else:
#    pkgdatadir = "@pkgdatadir@"
#    datadir = "@datadir@"
#    srcdir = "@srcdir@"
#    if '@pythondir@' not in sys.path:
#        sys.path.insert(0, '@pythondir@')
#    try:
#        import jhbuild
#    except ImportError:
#        sys.path.insert(0, srcdir)
pkgdatadir = None
datadir = None

srcdir = os.path.abspath(os.path.join(os.path.dirname(jhbuild.__file__), '../..'))

builtins.__dict__['PKGDATADIR'] = pkgdatadir
builtins.__dict__['DATADIR'] = datadir
builtins.__dict__['SRCDIR'] = srcdir

jhb_env = {}


def addpath_override(oldfunc, *args, **kwargs):
    global jhb_env
    variable = args[0]
    # value = args[1]
    # situation = jhb_env.setdefault(variable, [])
    # prepend = kwargs.get('prepend', True)
    # if prepend:
    #     situation.insert(0, value)
    # else:
    #     situation.append(value)
    import os
    oldenv = os.environ.get(variable, '').split(os.pathsep)
    jhbvalues = jhb_env.get(variable, [])
    # print (oldenv, jhbvalues, variable)
    oldfunc(*args, **kwargs)
    newenv = {i: val
              for i, val in enumerate(os.environ[variable].split(os.pathsep))}
    for i, val in newenv.items():
        if val in oldenv + jhbvalues:
            continue
        situation = jhb_env.setdefault(variable, [])
        situation.insert(-1 if i != 0 else 0, val)


def create_environment_vars(env):
    from os import environ, pathsep
    csh = 'csh' in environ.get('SHELL', 'bash')
    if csh:
        export = 'setenv'
        sep = ' '
    else:
        export = 'export'
        sep = '='
    string = []
    for var, val in env.items():
        string.append(sep.join((' '.join([export, var]), pathsep.join(val))))
    return '\n'.join(string)+'\n'


def read_environment_vars(ifile):
    from os import pathsep
    oldenv = {}
    for line in ifile.readlines():
        if line.startswith('export'):
            sep = '='
        elif line.startswith('setenv'):
            sep = ' '
        else:
            continue
        val = line.split(sep)[-1].split(pathsep)
        var = line.split(' ')[1].split(sep)[0]
        oldenv[var] = [v.rstrip('\n') for v in val if '$'+var not in v]
    return oldenv


def create_environment_script(env):
    from os import environ, path
    prefix = environ['JHBUILD_PREFIX']
    root = path.join(prefix, 'bin')
    if not path.isdir(root):
        return
    oldenv = {}
    filename = path.join(root, 'bigdftvars.sh')
    if path.isfile(filename):
        ifile = open(filename)
        oldenv = read_environment_vars(ifile)
        ifile.close()
    bigdft_env = {'BIGDFT_ROOT': [root]}
    for k, v in env.items():
        bigdft_env[k] = v + [vv for vv in oldenv.get(k, []) if vv not in v] + \
            ['$'+k]
    for k in [var for var in oldenv if var not in bigdft_env]:
        bigdft_env[k] = oldenv[k] + ['$'+k]
    ofile = open(filename, 'w')
    ofile.write(create_environment_vars(bigdft_env))
    ofile.close()


old_addpath = env.addpath
env.addpath = partial(addpath_override, old_addpath)
jhbuild.main.main(sys.argv[1:])

# this part should combine the pre-existing bigdftvars with the new variables
create_environment_script(jhb_env)
