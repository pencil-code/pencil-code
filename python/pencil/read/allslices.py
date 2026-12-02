# allslices.py
#
# Read the slice files.
"""
Contains the classes and methods to read slice files.
"""

import numpy as np
from math import ceil
import warnings
from pencil.util import copy_docstring, PencilArray


class SliceSeries(object):
    """
    SliceSeries -- holds Pencil Code slices data and methods.
    """

    def __init__(self):
        """
        Fill members with default values.
        """

        self.t = np.array([])

    def keys(self):
        return list(self.__dict__.keys())

    @staticmethod
    def _plane_axis_order(extension):
        """
        axis_order for the (nt, vsize, hsize) array of a given slice plane
        extension (see pencil.util.PencilArray). 'v'/'h' are used for the 'r'
        (spherical-shell) plane, whose two spatial axes are not clearly
        established here (see hsize/vsize computation above).
        """
        if extension in ("xy", "Xy", "xy2", "xy3", "xy4"):
            return ("t", "y", "x")
        if extension in ("xz", "xz2", "xz3"):
            return ("t", "z", "x")
        if extension in ("yz", "yz2", "yz3"):
            return ("t", "z", "y")
        if extension == "r":
            return ("t", "v", "h")
        return None

    def read(
        self,
        field="",
        extension="",
        datadir="data",
        proc=-1,
        old_file=False,
        precision="f",
        iter_list=list(),
        quiet=True,
        tstart=False,
        tend=False,
        downsample=1,
    ):
        """
        read(field='', extension='', datadir='data', proc=-1, old_file=False,
             precision='f', iter_list=list(), quiet=True,
             tstart=False, tend=False, downsample=1)

        Read Pencil Code slice data.

        Parameters
        ----------
        field : string or list of strings
            Name of the field(s) to be read.

        extension : string or list of strings
            Specifies the plane slice(s).

        datadir : string
            Directory where the data is stored.

        proc : int
            Processor to be read. If -1 read all and assemble to one array.

        old_file : bool
            Flag for reading old file format.

        precision : string
            Precision of the data. Either float 'f' or double 'd'.

        iter_list : list
            Iteration indices for which to sample the slices.

        quiet : bool
            Flag for switching off output.

        tstart : float
            Start time interval from which to sample slices.

        tend : float
            End time interval from which to sample slices.

        downsample : integer
            Sample rate to reduce slice array size.

        Returns
        -------
        Class containing the fields and slices as attributes.

        Notes
        -----
        - Use the attribute keys to get a list of attributes
        - self.coordinate is the 1-based index of the slice including ghost zones at each output time
        - self.position is the coordinate value of the slice at each output time
        - Each plane attribute (self.xy, self.xy2, self.xy3, self.xy4, self.xz,
          self.yz, self.r, ...) holds one array per field, of shape
          (nt, vsize, hsize):
            - xy, xy2, xy3, xy4: (nt, ny, nx)
            - xz:                (nt, nz, nx)
            - yz:                (nt, nz, ny)
            - r:                 (nt, vsize, hsize), sizes as stored in
                                  slice_position.dat
          i.e. of the two spatial axes in the plane, the one that comes
          later in the extension name (e.g. "y" in "xy", "z" in "xz"/"yz")
          is the outer/slower-varying one and comes first, matching the
          [..., z, y, x] axis order used throughout pencil.read (e.g.
          read.var).
        - Each such array is a pencil.util.PencilArray; its .axis_order
          attribute names the axes (e.g. ('t', 'y', 'x') for vsl.xy.rho),
          and .reorder(...) returns a view with axes permuted by label, e.g.
          vsl.xy.rho.reorder('x', 'y', 't').

        Examples
        --------
        >>> vsl = pc.read.slices()
        >>> vsl.keys()
        t
        xy
        xy2
        xz
        yz
        position
        coordinate
        """

        import os
        import sys
        import numpy as np
        from scipy.io import FortranFile
        from pencil import read

        param = read.param(datadir=datadir, quiet=True)

        if not isinstance(iter_list, list):
            if not isinstance(iter_list, (int,np.int32,np.int64)):
                print("iter_list must be an integer or integer list, ignoring")
                iter_list = list()
            else:
                iter_list = [iter_list]

        if param.io_strategy == "HDF5":
            import h5py
            # Define the directory that contains the slice files.
            slice_dir = os.path.join(datadir, "slices")
            # Initialize the fields list.
            if field:
                if isinstance(field, list):
                    field_list = field
                else:
                    field_list = [field]
            else:
                # Find the existing fields.
                field_list = []
                for file_name in os.listdir(slice_dir):
                    field_list.append(file_name.split("_")[0])
                # Remove duplicates.
                field_list = list(set(field_list))
            # Initialize the extensions list.
            if extension:
                if isinstance(extension, list):
                    extension_list = extension
                else:
                    extension_list = [extension]
            else:
                # Find the existing extensions.
                extension_list = []
                for file_name in os.listdir(slice_dir):
                    extension_list.append(file_name.split("_")[1].split(".")[0])
                # Remove duplicates.
                extension_list = list(set(extension_list))

            if len(iter_list) > 0:
                nt = len(iter_list)
                if tstart or tend:
                    print(
                        "read.slices: using iter_list.",
                        "If tstart or tend required set iter_list=None",
                    )
                tstart = False
                tend = False
            else:
                nt = None
            pos_object = _Foo()
            ind_object = _Foo()
            for extension in extension_list:
                if not quiet:
                    print("Extension: " + str(extension))
                    sys.stdout.flush()
                # This one will store the data.
                ext_object = _Foo()
                pos_list = []
                ind_list = []
                for field in field_list:
                    if not quiet:
                        print("  -> Field: " + str(field))
                        sys.stdout.flush()
                    # Compose the file name according to field & extension.
                    file_name = os.path.join(slice_dir, field + "_" + extension + ".h5")
                    with h5py.File(file_name, "r") as ds:
                        if not nt:
                            if not tend:
                                nt = len(ds.keys()) - 1
                                if not tstart:
                                    iter_list = list(np.arange(nt) + 1)
                                else:
                                    it = 1
                                    while it < ds["last"][0]:
                                        if ds[str(it) + "/time"][()] >= tstart:
                                            break
                                        it += 1
                                        if not quiet:
                                            print(
                                                "iter_list: it={}, time={}".format(
                                                    it, ds[str(it + 1) + "/time"][()]
                                                )
                                            )
                                    iter_list = list(np.arange(nt - it) + it + 1)
                            else:
                                it = 1
                                while it < ds["last"][0]:
                                    if ds[str(it) + "/time"][()] >= tstart:
                                        if ds[str(it) + "/time"][()] > tend:
                                            break
                                        iter_list.append(it)
                                        if not quiet:
                                            print(
                                                "iter_list: it={}, time={}".format(
                                                    it, ds[str(it) + "/time"][()]
                                                )
                                            )
                                    it += 1
                        nt = len(iter_list)
                        istart = 0
                        if not quiet:
                            print("iter_list, start", iter_list, istart)
                        if downsample > 1:
                            downsample = max(1, int(downsample))
                        # On-disk HDF5 slice data is already stored as
                        # [slow, fast] (e.g. [y,x] for xy); shape here
                        # follows the same (nt, vsize, hsize) convention
                        # as the Fortran-file branch below.
                        vsize = int(ceil(ds["1/data"].shape[0]/float(downsample)))
                        hsize = int(ceil(ds["1/data"].shape[1]/float(downsample)))
                        slice_series = PencilArray(
                            np.zeros([nt, vsize, hsize], dtype=precision),
                            axis_order=self._plane_axis_order(extension),
                        )
                        for it in iter_list:
                            if ds.__contains__(str(it)):
                                try:
                                    slice_series[istart] = ds[str(it) + "/data"][::downsample,::downsample]
                                except Exception:
                                    print("{} data corrupted or missing".format(it))
                                    continue
                            else:
                                print("no data at {} in ".format(it) + file_name)
                            istart += 1
                        add_pos = len(pos_list) == 0
                        if self.t.size == 0:
                            self.t = list()
                            for it in iter_list:
                                self.t.append(ds[str(it) + "/time"][()])
                                if add_pos:
                                    ind_list.append(ds[str(it) + "/coordinate"][0])
                                    pos_list.append(ds[str(it) + "/position"][()])
                            self.t = np.array(self.t).astype(precision)
                            setattr(pos_object, extension, np.array(pos_list))
                            setattr(ind_object, extension, np.array(ind_list))
                        else:
                            if add_pos:
                                for it in iter_list:
                                    ind_list.append(ds[str(it) + "/coordinate"][0])
                                    pos_list.append(ds[str(it) + "/position"][()])
                                setattr(pos_object, extension, np.array(pos_list))
                                setattr(ind_object, extension, np.array(ind_list))
                    setattr(ext_object, field, slice_series)
                plane_keys = ext_object.__dict__.keys()
                plane_keys = list(ext_object.__dict__.keys())
                if "keys" in plane_keys:
                    plane_keys.remove("keys")
                setattr(ext_object, "keys", plane_keys)

                setattr(self, extension, ext_object)
                setattr(self, "position", pos_object)
                setattr(self, "coordinate", ind_object)
        else:
            # Define the directory that contains the slice files.
            grid = read.grid(datadir=datadir, quiet=True)
            print("reading grid data for slice positions")
            if proc < 0:
                slice_dir = datadir
            else:
                if param.io_strategy == "dist":
                    slice_dir = os.path.join(datadir, "proc{0}".format(proc))
                else:
                    if param.io_strategy == "collect":
                        proc=-1
                        warnings.warn("proc>=0 not meaningful for param.io_strategy = 'collect'; ignored")
                    else:
                        raise ValueError("proc>=0 not implemented for param.io_strategy = 'collect_xy*'")

            # Initialize the fields list.
            if field:
                if isinstance(field, list):
                    field_list = field
                else:
                    field_list = [field]
            else:
                # Find the existing fields.
                field_list = []
                for file_name in os.listdir(slice_dir):
                    if file_name[:6] == "slice_":
                        field_list.append(file_name.split(".")[0][6:])
                # Remove duplicates.
                field_list = list(set(field_list))
                try:
                    field_list.remove("position")
                except Exception:
                    pass

            # Initialize the extensions list.
            if extension:
                if isinstance(extension, list):
                    extension_list = extension
                else:
                    extension_list = [extension]
            else:
                # Find the existing extensions.
                extension_list = []
                for file_name in os.listdir(slice_dir):
                    if file_name[:6] == "slice_":
                        extension_list.append(file_name.split(".")[1])
                # Remove duplicates.
                extension_list = sorted(set(extension_list))
                try:
                    extension_list.remove("dat")
                except Exception:
                    pass

            if len(iter_list) > 0:
                nt = len(iter_list)
                if tstart or tend:
                    print(
                        "read.slices: using iter_list.",
                        "If tstart or tend required set iter_list=None",
                    )
                tstart = False
                tend = False
            else:
                nt = None
            pos_object = _Foo()
            ind_object = _Foo()
            inds = list()
            if proc < 0: 
                slicepos_fn = os.path.join(datadir,"slice_position.dat")
            else:
                if param.io_strategy == "dist":
                    slicepos_fn = os.path.join(datadir,"proc{0}".format(proc),"slice_position.dat")
                else:
                    raise ValueError("proc>=0 only meaningful for param.io_strategy = 'dist'")
            try:
                slicepos = open(slicepos_fn, 'r')
            except FileNotFoundError:
                print("slice position file '"+slicepos_fn+"' not found")
                if param.io_strategy == "dist":
                    print("    most likely because pc_read_*videofiles was not run")
                return

            # slice_position.dat: one line per plane in this order (the r-slice
            # line is the 8th; planes added later follow it).
            plane_names = ["xy", "xy2", "xy3", "xy4", "xz", "xz2", "yz", "r",
                           "xz3", "yz2", "yz3"]
            plane_inds = {}
            for name, line in zip(plane_names, slicepos):
                tokens = line.strip().split()
                if len(tokens) > 1 and tokens[0] == "T":
                    plane_inds[name] = 0 if name == "r" else int(tokens[1])
            slicepos.close()
            if "r" in extension_list:
                inds = [0]*len(extension_list)
            else:
                inds = [plane_inds.get(ext, 1) for ext in extension_list]
            for extension, ind in zip(extension_list,inds):
                if not quiet:
                    print("Extension: " + str(extension))
                    sys.stdout.flush()
                # This one will store the data.
                ext_object = _Foo()
                pos_list = list()
                ind_list = list()
                for field in field_list:
                    if not quiet:
                        print("  -> Field: " + str(field))
                        sys.stdout.flush()
                    # Compose the file name according to field and extension.
                    datadir = os.path.expanduser(datadir)
                    if proc < 0:
                        file_name = os.path.join(
                            datadir, "slice_" + field + "." + extension
                        )
                    else:
                        file_name = os.path.join(
                            datadir,
                            "proc{0}".format(proc),
                            "slice_" + field + "." + extension,
                        )

                    dim = read.dim(datadir, proc)
                    if dim.precision == "D":
                        read_precision = "d"
                    else:
                        read_precision = "f"

                    # Set up slice plane. hsize/vsize become the fast/slow
                    # (x-like/y-or-z-like) axis lengths of the returned
                    # (nt, vsize, hsize) array -- see Notes in read().
                    if extension == "xy" or extension == "Xy" or extension == "xy2" or extension == "xy3" or extension == "xy4":
                        hsize = dim.nx
                        vsize = dim.ny
                        pos = grid.z[ind-1]
                    elif extension in ("xz", "xz2", "xz3"):
                        hsize = dim.nx
                        vsize = dim.nz
                        pos = grid.y[ind-1]
                    elif extension in ("yz", "yz2", "yz3"):
                        hsize = dim.ny
                        vsize = dim.nz
                        pos = grid.x[ind-1]
                    elif extension == "r":
                        # Read grid size of radial slices by iterating to the last
                        # line of slice_position.dat. This will break if/when there
                        # are changes to slice_position.dat!
                        slicepos_fn = os.path.join(datadir, "slice_position.dat")
                        slicepos = open(slicepos_fn, 'r')
                        for line in slicepos:
                            line = line.strip()
                        pars = line.split()
                        hsize = int(pars[1])
                        vsize = int(pars[2])
                        #slicepos.close()
                        pos = param.r_rslice
                    else:
                        raise ValueError("Unknown extension: {}".format(extension))

                    try:
                        infile = FortranFile(file_name)
                    except Exception:
                        continue

                    # Collected slice records end with (time, position): take the
                    # position from each record, as it may vary in time (e.g. for
                    # slice_position='x', slices following an extremum).
                    if extension == "r" or old_file or proc >= 0:
                        def record_pos(raw_data, pos=pos, ind=ind):
                            return pos, ind
                    else:
                        gcoord = {"x": grid.x, "y": grid.y, "z": grid.z}[
                            "x" if extension.startswith("yz") else ("y" if extension.startswith("xz") else "z")
                        ]
                        def record_pos(raw_data, gcoord=gcoord):
                            rpos = raw_data[-1]
                            return rpos, int(np.argmin(np.abs(gcoord - rpos))) + 1

                    islice = 0
                    it = 0
                    self.t = list()
                    slice_series = list()
                    add_pos = len(pos_list) == 0
                    if not quiet:
                        print("  -> Reading... ", file_name)
                        sys.stdout.flush()
                    if not nt:
                        iter_list = list()
                    if not quiet:
                        print("Entering while loop")
                    while True:
                        try:
                            raw_data = infile.read_record(dtype=read_precision).astype(
                                precision
                            )
                        except ValueError:
                            break
                        except TypeError:
                            break

                        if old_file:
                            time = raw_data[-1]
                        else:
                            time = raw_data[-2:-1]
                        if time >= tstart or not tstart:
                            if tend:
                                if time <= tend:
                                    self.t.append(time)
                                    if old_file:
                                        slice_series.append(raw_data[:-1])
                                    else:
                                        slice_series.append(raw_data[:-2])
                                    if add_pos:
                                        rpos, rind = record_pos(raw_data)
                                        ind_list.append(rind)
                                        pos_list.append(rpos)
                                    islice += 1
                            elif it in iter_list or not nt:
                                self.t.append(time)
                                if old_file:
                                    slice_series.append(raw_data[:-1])
                                else:
                                    slice_series.append(raw_data[:-2])
                                if add_pos:
                                    rpos, rind = record_pos(raw_data)
                                    ind_list.append(rind)
                                    pos_list.append(rpos)
                                islice += 1
                        it += 1
                    if not quiet:
                        print("  -> Done")
                        sys.stdout.flush()

                    # Remove first entry and reshape.
                    if not quiet:
                        print("Reshaping array")
                        sys.stdout.flush()

                    if len(self.t) == 0:
                        warnings.warn(f"Slice data from {file_name} has length zero; skipping")
                        continue

                    self.t = np.array(self.t, dtype=precision)[:, 0]
                    slice_series = np.array(slice_series, dtype=precision)
                    # Resulting shape is (nt, vsize, hsize), i.e. [t, slow, fast].
                    slice_series = slice_series.reshape(islice, vsize, hsize)
                    if downsample > 1:
                        downsample = int(downsample)
                        tmp_series = list()
                        for iislice in range(islice):
                            tmp_series.append(slice_series[iislice, ::downsample, ::downsample])
                        slice_series = np.array(tmp_series)
                    slice_series = PencilArray(
                        slice_series, axis_order=self._plane_axis_order(extension)
                    )
                    setattr(ext_object, field, slice_series)
                setattr(pos_object, extension, np.array(pos_list))
                setattr(ind_object, extension, np.array(ind_list))

                setattr(self, extension, ext_object)
                setattr(self, "position", pos_object)
                setattr(self, "coordinate", ind_object)

class _Foo(object): pass

@copy_docstring(SliceSeries.read)
def slices(*args, **kwargs):
    """
    Wrapper for :py:meth:`SliceSeries.read`
    """
    slices_tmp = SliceSeries()
    slices_tmp.read(*args, **kwargs)
    return slices_tmp
