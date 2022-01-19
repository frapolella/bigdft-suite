"""
Provides utilities for BigDFT logging events
"""

import logging


levels = {'CRITICAL': logging.CRITICAL,
          'ERROR': logging.ERROR,
          'WARNING': logging.WARNING,
          'INFO': logging.INFO,
          'DEBUG': logging.DEBUG}


def _sanitise_loglvl(levelstr):
    """
    Clean the environment variable log level

    $EXPORT BigDFT_loglvl = LEVEL
    to change
    """
    if levelstr.upper() in levels.keys():
        return levelstr.upper()
    else:
        return None


def _format_iterable(iterable, exclude=None):
    """
    Format an iterable (list, tuple, dict) into a logfile safe string

    Arguments:
        iterable (list, tuple, set, dict):
            iterable to sort
        exclude (list, optional):
            keys to exclude
    Returns:
        (str):
            newline separated string
    """

    if exclude is None:
        exclude = []
    elif isinstance(exclude, str):
        exclude = [exclude]

    # not a true dispatch table, but allows mode compression
    dispatch = {dict: 0,
                list: 1,
                tuple: 1,
                set: 1,
                str: 2,
                }
    mode = dispatch[type(iterable)]

    # parse the iterable
    ret = ''
    if mode == 0:

        ret = '\n'.join([f'\t{a}: {v}' for a, v in iterable.items()
                        if a not in exclude])

    elif mode == 1:

        ret = '\n'.join([f'\t{v}' for v in iterable if v != ''])

    elif mode == 2:
        return iterable

    return '\n' + ret
