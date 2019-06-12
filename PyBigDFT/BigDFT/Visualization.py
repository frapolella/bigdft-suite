"""
This module has the routines and data structures necessary to allow one to
generate visualizations of a atomic systems.

"""


class VSimVisualizer():
    def __init__(self, filename, xsize=600, ysize=600):
        from gi.repository import v_sim, GLib, Gtk
        self.win = v_sim.UiRenderingWindow.new(xsize, ysize, True, True)
        self.loop = GLib.MainLoop.new(None, False)
        self.win.connect_object('destroy', GLib.MainLoop.quit, self.loop)
        self.main = Gtk.Window.new(Gtk.WindowType.TOPLEVEL)
        self.main.add(self.win)
        self.main.show_all()
        self._set_file(filename)

    def _set_file(self, filename):
        from gi.repository import v_sim
        self.data = v_sim.DataAtomic.new_withFile(filename)
        self.data.load(0, None)
        self.win.getGlScene().setData(self.data)
        # v_sim.basic_parseConfigFiles()

    def show(self):
        # from gi.repository import GLib
        self.loop.run()

    def colorize_by_fragments(self):
        from gi.repository import v_sim
        self._scene_colorizer(v_sim, self.data, self.win.getGlScene())

    def _scene_colorizer(self, v_sim, data, scene):
        nodes = scene.getNodes()
        frag = data.getNodeProperties("Fragment")
        c = v_sim.DataColorizerFragment.new()
        c.setNodeModel(frag)
        nodes.pushColorizer(c)
        c.setActive(True)

    def colorizer_script(self, filename):
        import inspect
        towrite = ['scene = ' +
                   'v_sim.UiMainClass.getDefaultRendering().getGlScene()',
                   'data = scene.getData()']
        for line in inspect.getsource(self._scene_colorizer).split('\n')[1:]:
            towrite.append(line.lstrip(' '))
        f = open(filename, 'w')
        for line in towrite:
            f.write(line + '\n')
        f.close()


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
        if fragid not in fragcolors:
            continue
        outstr += "mol addrep 0\n"
        outstr += """mol modselect """ + str(modid) + """ 0 index """
        outstr += " ".join([str(x) for x in range(atomstart, atomend)])
        outstr += "\n"
        outstr += """mol modcolor """
        outstr += str(modid) + """ 0 ColorID """ + \
            fragcolors[fragid] + """\n"""
        modid += 1

    # Finally, write to file.
    with open(outfile, "w") as ofile:
        ofile.write(outstr)
