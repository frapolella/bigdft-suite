"""
This module has the routines and data structures necessary to allow one to
generate visualizations of a atomic systems.

"""


def generate_vmd_script(system, geomfile, outfile, fragcolors=None):
    """
    Generates a script for visualizing a system using the VMD program.
    This script needs to point to a geometry file, and it is your
    responsibility to generate this geometry file.

    Args:
      system (Fragments.System): the system to visualize.
      geomfile (str): the name of the geometry file.
      outfile (str): the name of the file to write the script to.
    """

    # If fragcolors is not specified, we will generate it ourselves.
    fragcolors = {}
    for i, s in enumerate(system):
        # 16 is black, which we will reserve.
        if i % 32 == 16:
            c = str(32)
        else:
            c = str(i % 32)
        fragcolors[s] = c

    # The header of the script file draws the whole system in black.
    outstr = """mol default style CPK\n"""
    outstr += """mol new """ + geomfile + "\n"
    outstr += """mol modcolor 0 0 ColorID 16\n"""

    # This part colors individual fragments.
    modid = 1
    atomstart = 0
    atomend = 0
    for fragid, frag in system.items():
        atomstart = atomend
        atomend = atomstart + len(frag)
        if not fragid in fragcolors:
            continue
        outstr += "mol addrep 0\n"
        outstr += """mol modselect """ + str(modid) + """ 0 index """
        outstr += " ".join([str(x) for x in range(atomstart, atomend)])
        outstr += "\n"
        outstr += """mol modcolor """
        outstr += str(modid) + """ 0 ColorID """ + fragcolors[fragid] + """\n"""
        modid += 1

    # Finally, write to file.
    with open(outfile, "w") as ofile:
        ofile.write(outstr)
