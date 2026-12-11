"""Data Analysis plugin for BM29: BioSaxs

* IntegrateMultiframe: perform the integration of many frames contained in a HDF5 file and average them

"""

__authors__ = ["Jérôme Kieffer"]
__contact__ = "Jerome.Kieffer@ESRF.eu"
__license__ = "MIT"
__copyright__ = "European Synchrotron Radiation Facility, Grenoble, France"
__date__ = "10/12/2026"
__status__ = "production"
__version__ = "0.6.0"

import copy
import json
import logging
import os
import posixpath
import time
from typing import NamedTuple

import freesas
import freesas.cormap
import h5py
import numpy
import pyFAI
import scipy
from pyFAI.containers import SolidAngleCorrection
from urllib3.util import parse_url

from dahu.factory import register
from dahu.plugin import Plugin
from dahu.utils import fully_qualified_name

from .common import (
    NORMAL_STYLE,
    SAXS_STYLE,
    Ispyb,
    KeyCache,
    Sample,
    SequenceIndex,
    calc_spottiness,
    cmp_float,
    cmp_int,
    create_nexus_sample,
    get_equivalent_frames,
    get_integrator,
    method,
    polarization_factor,
    str_,
)
from .icat import send_icat
from .ispyb import IspybConnector, NumpyEncoder
from .memcached import to_memcached
from .nexus import Nexus, from_isotime, get_isotime

version = __version__
logger = logging.getLogger("bm29.integrate")
try:
    import numexpr
except ImportError:
    logger.error("Numexpr is not installed, falling back on numpy's implementations")
    numexpr = None


class Accumulators(NamedTuple):
    """Raw accumulators of the azimuthal integration, one line per frame.

    They are the unreduced quantities pyFAI sums up in every radial bin, kept so
    that frames can be merged afterwards without re-integrating anything:
    `I = sum_signal/sum_normalization`.

    `sum_normalization2` and `count` are of no use for that simple average but are
    required to rebuild an `Integrate1dResult`, hence to merge frames with `union`.
    Beware that `sum_normalization2` only keeps its statistical meaning as long as
    the curves are not renormalized: it is then propagated for the sake of pyFAI's
    machinery alone. Downstream, use `sem` and never `std`.
    """
    sum_signal:numpy.ndarray
    sum_normalization:numpy.ndarray
    sum_normalization2:numpy.ndarray
    sum_variance_azimuthal:numpy.ndarray
    count:numpy.ndarray
    sum_variance_poisson:numpy.ndarray=None  # only needed when pixel splitting is enabled


class IntegrationResult(NamedTuple):
    radial:numpy.ndarray
    intensity:numpy.ndarray
    sigma:numpy.ndarray
    spottiness:numpy.ndarray=None
    accumulators:Accumulators=None
    raw_results:list=None


class CormapResult(NamedTuple):
    probability:float
    count:int
    tomerge:int


class AverageResult(NamedTuple):
    average:numpy.ndarray
    deviation:numpy.ndarray
    normalization:numpy.ndarray


@register
class IntegrateMultiframe(Plugin):
    """perform the integration of many frames contained in a HDF5 file and average them

    Input parameters:
    :param poni_file: configuration of the geometry
    :param input_file: path for the HDF5 file

    Typical JSON file:
    {
      "input_file": "/tmp/file1.h5",
      "output_file": "/tmp/file1.h5", # optional
      "frame_ids": [101, 102],
      "timestamps": [1580985678.47, 1580985678.58],
      "monitor_values": [1, 1.1],
      "storage_ring_current": [199.6, 199.5]
      "exposure_time": 0.1,
      "normalisation_factor": 1.0,
      "poni_file": "/tmp/example.poni",
      "mask_file": "/tmp/mask.edf",
      "npt": 1000,
      "q_scale": "linear", # can be arcsinh
      "q_range": [0, 20],  # 1/nm
      "absolute_solidangle": False, #True for merge SAXS-WAXS. Pay attention to normalization_factor->
      "energy": 12.0, # keV
      "fidelity_abs": 1e-5,
      "fidelity_rel": 1e-3,
      "hplc_mode": 0,
      "timeout": 10,
      "spottiness": true,  # azimuthal integration: heterogeneity of every frame (meniscus detection) + accumulators
      "average_out_monitor_values": False,  # use this to work around noisy beam stop diode reading.
      "sample": {
        "name": "bsa",
        "description": "protein description like Bovine Serum Albumin",
        "buffer": "description of buffer, pH, ...",
        "concentration": 0,
        "hplc": "column name and chromatography conditions",
        "temperature": 20,
        "temperature_env": 20},
      "ispyb": {
        "url": "http://ispyb.esrf.fr:1234",
        "login": "mx1234",
        "passwd": "secret",
        "pyarch": "/data/pyarch/mx1234/sample",
        "measurement_id": -1,
        "collection_id": -1
       }
    }
    """

    COPY_IMAGES = False

    def __init__(self):
        Plugin.__init__(self)
        self.sample = None
        self.ispyb = None
        self.input_file = None
        self._input_frames = None
        self._start_time = "2000-01-01T00:00:00Z"
        self._end_time = "2000-01-01T00:00:00Z"
        self.output_file = None
        self.nxs = None
        self.nb_frames = None
        self.ai = None
        self.npt = 1000
        self.timeout = 10
        self.unit = pyFAI.units.to_unit("q_nm^-1")
        self.q_range = None
        self.q_scale = "linear"
        # self.polarization_factor = 0.9 --> constant
        self.poni = self.mask = None
        self.energy = None
        # self.method = IntegrationMethod.select_method(1, "no", "csr", "opencl")[0] -> constant
        self.monitor_values = None
        self.normalization_factor = None
        self.scale_factor = None
        self.compute_spottiness = True
        self.to_pyarch = {}  # contains all the stuff to be sent to Ispyb and pyarch
        self.to_memcached = {}  # data to be shared via memcached
        self.seq = SequenceIndex(0)
        self.spot_thres = 3
        self.valid_frames = None  # Frames with flares
        self.frame_ids = []
        self.correct_solidangle = SolidAngleCorrection.RELATIVE

    def setup(self, kwargs=None):
        logger.debug("IntegrateMultiframe.setup")
        Plugin.setup(self, kwargs)

        self.sample = Sample._fromdict(self.input.get("sample", {}))
        if not self.sample.name:
            self.sample = Sample("Unknown sample", *self.sample[1:])

        self.timeout = self.input.get("timeout", self.timeout)
        self.input_file = self.input.get("input_file")
        if self.input_file is not None:
            self.wait_file(self.input_file, timeout=self.timeout)
        else:
            self.log_error(f"No valid input file provided {self.input_file}")

        self.to_pyarch["basename"] = os.path.splitext(os.path.basename(self.input_file))[0]
        if self.input_file is None:
            self.log_error("No input file provided", do_raise=True)
        self.output_file = self.input.get("output_file")
        if self.output_file is None:
            lst = list(os.path.splitext(self.input_file))
            lst.insert(1, "-integrate")
            dirname, basename = os.path.split("".join(lst))
            if __status__ == "development":
                dirname = dirname.replace("RAW_DATA", "NOBACKUP")
            else:
                dirname = dirname.replace("RAW_DATA", "PROCESSED_DATA")
            dirname = os.path.dirname(dirname)
            # dirname = os.path.join(dirname, "processed")
            dirname = os.path.join(dirname, "integrate")
            self.output_file = os.path.join(dirname, basename)
            if not os.path.isdir(dirname):
                try:
                    os.makedirs(dirname, exist_ok=True)
                except Exception as err:
                    self.log_warning(f"Unable to create dir {dirname}. {type(err)}: {err}")

            self.log_warning(f"No output file provided, using: {self.output_file}")
        #Manage gallery here
        dirname = os.path.dirname(self.output_file)
        gallery = os.path.join(dirname, "gallery")
        if not os.path.isdir(gallery):
            try:
                os.makedirs(gallery)
            except Exception as err:
                self.log_warning(f"Unable to create dir {gallery}. {type(err)}: {err}")
        ispydict = self.input.get("ispyb", {})
        ispydict["gallery"] = gallery
        self.ispyb = Ispyb._fromdict(ispydict)
        self.frame_ids = numpy.ascontiguousarray(self.input.get("frame_ids", []), dtype=numpy.uint32)
        self.nb_frames = len(self.frame_ids)
        self.npt = self.input.get("npt", self.npt)
        self.q_scale = self.input.get("q_scale", self.q_scale)
        self.q_range = self.input.get("q_range", self.q_range)
        if self.q_scale == "arcsinh":
            self.unit = pyFAI.units.to_unit("arcsinh(q.nm)_None")
            if self.q_range is not None:
                self.q_range = [numpy.arcsinh(i) for i in self.q_range]
        else:
            self.unit = pyFAI.units.to_unit(self.input.get("unit", self.unit))

        self.poni = self.input.get("poni_file")
        if self.poni is None:
            self.log_error("No poni-file provided! aborting", do_raise=True)
        self.mask = self.input.get("mask_file")
        self.energy = self.input.get("energy")
        if self.energy is None:
            self.log_error("No energy provided! aborting", do_raise=True)
        else:
            self.energy = numpy.float32(self.energy)  # It is important to fix the datatype of the energy
        self.monitor_values = numpy.array(self.input.get("monitor_values", 1), dtype=numpy.float64)
        if self.input.get("average_out_monitor_values"):
            self.log_warning("Averaging-out the monitor values !")
            self.monitor_values = numpy.zeros_like(self.monitor_values) + self.monitor_values.mean()

        self.compute_spottiness = bool(self.input.get("spottiness", True))
        self.normalization_factor = float(self.input.get("normalization_factor", 1))
        self.scale_factor = float(self.input.get("exposure_time", 1)) / self.normalization_factor
        if self.input.get("absolute_solidangle", False):
            self.correct_solidangle = SolidAngleCorrection.ABSOLUTE

    def teardown(self):
        Plugin.teardown(self)
        logger.debug("IntegrateMultiframe.teardown")
        # export the output file location
        self.output["output_file"] = self.output_file
        self.output["monitor_noise_%"] = 100 * self.monitor_values.std() / self.monitor_values.mean()
        if self.nxs is not None:
            self.nxs.close()
        if self.ai is not None:
            self.ai = None
        # clean cache
        if self._input_frames is not None:
            self._input_frames = None
        self.monitor_values = None
        self.to_pyarch = None
        self.ispyb = None

    @property
    def input_frames(self):
        "For performance reasons, all frames are read in one bloc and cached, this returns a 3D numpy array"
        if self._input_frames is None:
            try:
                with Nexus(self.input_file, "r", timeout=self.timeout) as nxs:
                    entry = nxs.get_entries()[0]
                    if "measurement" in entry:
                        measurement = entry["measurement"]
                    else:
                        self.log_error(f"No measurement in entry: {entry} of data_file: {self.input_file}")
                    self._input_frames = measurement["data"][...]
                    try:
                        # h5py hands over `bytes` for string datasets: decode them here
                        self._start_time = str_(entry["start_time"][()])
                        self._end_time = str_(entry["end_time"][()])
                    except Exception as err:
                        self.log_error(f"Unable to read time {type(err)}: {err!s}", do_raise=False)
            except Exception as err:
                self.log_error(f"Unable to read images {type(err)}: {err!s}", do_raise=True)
        return self._input_frames

    def process(self):
        "does the integration of a set of frames"
        logger.debug("IntegrateMultiframe.process")
        self.ai = get_integrator(KeyCache(self.npt, self.unit, self.poni, self.mask, self.energy))
        self.create_nexus()
        self.output["memcached"] = self.send_to_memcached()
        self.send_to_ispyb()
        #self.output["icat"] =
        self.send_to_icat()

    def wait_file(self, filename, timeout=None):
        """Wait for a file to appear on a filesystem

        :param filename: name of the file
        :param timeout: time-out in seconds

        Raises an exception and ends the processing in case of missing file!
	"""
        timeout = self.timeout if timeout is None else timeout
        end_time = time.perf_counter() + timeout
        dirname = os.path.dirname(filename) or "."
        while not os.path.isdir(dirname):
            if time.perf_counter() > end_time:
                self.log_error(f"Filename {filename} did not appear in {timeout} seconds")
            time.sleep(0.1)
            os.stat(os.path.dirname(dirname))

        while not os.path.exists(filename):
            if time.perf_counter() > end_time:
                self.log_error(f"Filename {filename} did not appear in {timeout} seconds")
            time.sleep(0.1)
            os.stat(dirname)

        while not os.stat(filename).st_size:
            if time.perf_counter() > end_time:
                self.log_error(f"Filename {filename} did not appear in {timeout} seconds")
            time.sleep(0.1)
            os.stat(dirname)
        appear_time = time.perf_counter() - end_time + timeout
        if appear_time > 1.0:
            self.log_warning(f"Filename {filename} took {appear_time:.3f}s to appear on filesystem!")

    def create_nexus(self):
        "create the nexus result file with basic structure"
        dirname = os.path.dirname(self.output_file)
        if dirname and not os.path.isdir(dirname):
            # The two detectors of one scan write into the same output directory:
            # several integrate jobs can create it at the same time.
            os.makedirs(dirname, exist_ok=True)
        creation_time = os.stat(self.input_file).st_ctime
        nxs = self.nxs = Nexus(self.output_file, mode="w", creator="dahu")

        entry_grp = nxs.new_entry("entry", self.input.get("plugin_name", "dahu"),
                              title='BioSaxs multiframe integration',
                              force_time=get_isotime(creation_time))
        nxs.h5.attrs["default"] = entry_grp.name.strip("/")

        # Configuration
        cfg_grp = nxs.new_class(entry_grp, "configuration", "NXnote")
        cfg_grp.create_dataset("data", data=json.dumps(self.input, indent=2, separators=(",\r\n", ":\t")))
        cfg_grp.create_dataset("format", data="text/json")

        # Process 0: Measurement group
        measurement_grp = nxs.new_class(entry_grp, "0_measurement", "NXdata")
        measurement_grp.attrs["SILX_style"] = SAXS_STYLE
        measurement_grp["sequence_index"] = self.seq()

        # Instrument
        instrument_grp = nxs.new_instrument(entry_grp, "BM29")
        instrument_grp["name"] = "BioSaxs"
        source_grp = nxs.new_class(instrument_grp, "ESRF", "NXsource")
        source_grp["type"] = "Synchrotron X-ray source"
        source_grp["name"] = "European Synchrotron Radiation Facility"
        source_grp["probe"] = "X-ray"
        current = numpy.ascontiguousarray(self.input.get("storage_ring_current", []), dtype=numpy.float32)
        current_ds = source_grp.create_dataset("current",
                                               data=current)
        current_ds.attrs["units"] = "mA"
        current_ds.attrs["interpretation"] = "spectrum"

        # Sample: outsourced !
        create_nexus_sample(self.nxs, entry_grp, self.sample)

        monochromator_grp = nxs.new_class(instrument_grp, "multilayer", "NXmonochromator")
        wl_ds = monochromator_grp.create_dataset("wavelength", data=numpy.float32(self.ai.wavelength * 1e10))
        wl_ds.attrs["units"] = "Å"
        wl_ds.attrs["resolution"] = 0.014
        nrj_ds = monochromator_grp.create_dataset("energy", data=self.energy)
        nrj_ds.attrs["units"] = "keV"
        nrj_ds.attrs["resolution"] = 0.014

        detector_grp = nxs.new_class(instrument_grp, self.ai.detector.name, "NXdetector")
        dist_ds = detector_grp.create_dataset("distance", data=self.ai.dist)
        dist_ds.attrs["units"] = "m"
        xpix_ds = detector_grp.create_dataset("x_pixel_size", data=self.ai.pixel2)
        xpix_ds.attrs["units"] = "m"
        ypix_ds = detector_grp.create_dataset("y_pixel_size", data=self.ai.pixel1)
        ypix_ds.attrs["units"] = "m"
        f2d = self.ai.getFit2D()
        xbc_ds = detector_grp.create_dataset("beam_center_x", data=f2d["centerX"])
        xbc_ds.attrs["units"] = "pixel"
        ybc_ds = detector_grp.create_dataset("beam_center_y", data=f2d["centerY"])
        ybc_ds.attrs["units"] = "pixel"
        mask = self.ai.detector.mask
        mask_ds = detector_grp.create_dataset("pixel_mask", data=mask, **cmp_int)
        mask_ds.attrs["interpretation"] = "image"
        mask_ds.attrs["long_name"] = "Mask for invalid/hidden pixels"
        mask_ds.attrs["filename"] = self.input.get("mask_file")
        ct_ds = detector_grp.create_dataset("count_time", data=self.input.get("exposure_time"))
        ct_ds.attrs["units"] = "s"
        timestamps = self.input.get("timestamps")
        if not timestamps:
            # No timestamp provided: interpolate between the start and the end of the scan
            nframes = self.input_frames.shape[0]
            try:
                start = from_isotime(self._start_time)
                stop = from_isotime(self._end_time)
            except Exception as err:
                start = stop = None
                self.log_warning(f"Unable to parse the acquisition time of {self.input_file}. {type(err)}: {err}")
            if start is None or stop is None:
                self.log_warning(f"No timestamp available for {self.input_file}, using the file creation time")
                start = stop = creation_time
            timestamps = numpy.linspace(start, stop, nframes)
        time_ds = detector_grp.create_dataset("timestamps",
                                              data=numpy.ascontiguousarray(timestamps, dtype=numpy.float64))
        time_ds.attrs["units"] = "s"
        time_ds.attrs["interpretation"] = "spectrum"

        frame_ds = detector_grp.create_dataset("frame_ids", data=self.frame_ids)
        frame_ds.attrs["long_name"] = "Frame number"
        frame_ds.attrs["interpretation"] = "spectrum"
        if self.COPY_IMAGES:
            data = self.input_frames
            frames_ds = detector_grp.create_dataset("frames",
                                                     data=data,
                                                     chunks=(1,) + data.shape[-2:],
                                                     **cmp_int)
            frames_ds.attrs["interpretation"] = "image"
            measurement_grp["images"] = frames_ds
        else:  # use external links
            with Nexus(self.input_file, "r", timeout=self.timeout) as nxsr:
                entry = nxsr.get_entries()[0]
                if "measurement" in entry:
                    measurement = entry["measurement"]
                else:
                    self.log_error(f"No measurement in entry: {entry} of data_file: {self.input_file}")
                h5path = measurement["data"].name
            rel_path = os.path.relpath(os.path.abspath(self.input_file), os.path.dirname(os.path.abspath(self.output_file)))
            measurement_grp["images"] = detector_grp["frames"] = h5py.ExternalLink(rel_path, h5path)

        measurement_grp.attrs["signal"] = "images"

        diode_grp = nxs.new_class(instrument_grp, "beamstop_diode", "NXdetector")
        diode_ds = diode_grp.create_dataset("diode",
                                            data=numpy.ascontiguousarray(self.monitor_values, numpy.float32))
        diode_ds.attrs["interpretation"] = "spectrum"
        diode_ds.attrs["units"] = "A"
        diode_ds.attrs["comment"] = "I1 = raw flux (I0) multiplied with the absorption of the sample"
        nf_ds = diode_grp.create_dataset("normalization_factor", data=self.normalization_factor)
        nf_ds.attrs["comment"] = "used to convert in abolute scattering"

        # few hard links
        measurement_grp["diode"] = diode_ds
        measurement_grp["timestamps"] = time_ds
        measurement_grp["ring_curent"] = current_ds

    # Process 1: pyFAI
        integration_grp = nxs.new_class(entry_grp, "1_integration", "NXprocess")
        integration_grp["sequence_index"] = self.seq()
        integration_grp["program"] = "pyFAI"
        integration_grp["version"] = pyFAI.version
        integration_grp["date"] = get_isotime()
        cfg_grp = nxs.new_class(integration_grp, "configuration", "NXnote")
        cfg_grp.create_dataset("data", data=json.dumps(self.ai.get_config(), indent=2, separators=(",\r\n", ": ")))
        cfg_grp.create_dataset("format", data="text/json")
        cfg_grp.create_dataset("file_name", data=self.poni)
        pol_ds = cfg_grp.create_dataset("polarization_factor", data=polarization_factor)
        pol_ds.attrs["comment"] = "Between -1 and +1, 0 for circular"
        cfg_grp.create_dataset("integration_method", data=json.dumps(method.method._asdict()))
        integration_data = nxs.new_class(integration_grp, "result", "NXdata")
        integration_grp.attrs["title"] = str(self.sample)

    # Stage 1 processing: Integration frame per frame
        integrate1_result = self.process1_integration(self.input_frames)

        radial_unit, unit_name = str(self.unit).split("_", 1)
        q = numpy.ascontiguousarray(integrate1_result.radial, numpy.float32)
        I = numpy.ascontiguousarray(integrate1_result.intensity, dtype=numpy.float32)
        sigma = numpy.ascontiguousarray(integrate1_result.sigma, dtype=numpy.float32)

        self.to_memcached[radial_unit] = q
        self.to_memcached["I"] = I
        self.to_memcached["sigma"] = sigma

        q_ds = integration_data.create_dataset(radial_unit, data=q)
        q_ds.attrs["units"] = unit_name
        q_ds.attrs["long_name"] = "Scattering vector q (nm⁻¹)"

        int_ds = integration_data.create_dataset("I", data=I)
        std_ds = integration_data.create_dataset("errors", data=sigma)
        integration_data.attrs["signal"] = "I"
        integration_data.attrs["axes"] = [".", radial_unit]
        integration_data.attrs["SILX_style"] = SAXS_STYLE

        int_ds.attrs["interpretation"] = "spectrum"
        int_ds.attrs["units"] = "arbitrary"
        int_ds.attrs["long_name"] = "Intensity (absolute, normalized on water)"
        # int_ds.attrs["uncertainties"] = "errors" This does not work
        int_ds.attrs["scale"] = "log"
        std_ds.attrs["interpretation"] = "spectrum"

        if integrate1_result.accumulators is not None:
            acc = integrate1_result.accumulators
            acc_grp = nxs.new_class(integration_grp, "accumulators", "NXcollection")
            acc_grp.attrs["comment"] = ("Unreduced sums of the azimuthal integration, one line per frame. "
                                        "The intensity of a set of frames is obtained without re-integrating "
                                        "anything: sum_signal.sum(axis=0)/sum_normalization.sum(axis=0), or by "
                                        "rebuilding Integrate1dResult objects and merging them with `union`.")
            acc_grp[radial_unit] = q_ds
            acc_grp["frame_ids"] = frame_ds
            # sum_normalization2 and count are needed to rebuild an Integrate1dResult (i.e. for `union`)
            datasets = [("sum_signal", acc.sum_signal, "Σᵢ signalᵢ"),
                        ("sum_normalization", acc.sum_normalization, "Σᵢ normalizationᵢ"),
                        ("sum_normalization2", acc.sum_normalization2, "Σᵢ normalizationᵢ²"),
                        ("sum_variance_azimuthal", acc.sum_variance_azimuthal, "Σᵢ varianceᵢ, azimuthal error model"),
                        ("count", acc.count, "Σᵢ pixel countᵢ")]
            if acc.sum_variance_poisson is not None:
                datasets.append(("sum_variance_poisson", acc.sum_variance_poisson,
                                 "Σᵢ varianceᵢ, poissonian error model"))
            for name, data, long_name in datasets:
                acc_ds = acc_grp.create_dataset(name, data=numpy.ascontiguousarray(data, dtype=numpy.float32), **cmp_float)
                acc_ds.attrs["interpretation"] = "spectrum"
                acc_ds.attrs["long_name"] = long_name
            if acc.sum_variance_poisson is None:
                # Without pixel splitting every coefficient is 1, hence the poissonian
                # variance of a bin is simply the sum of the signal it contains.
                acc_grp["sum_variance_poisson"] = acc_grp["sum_signal"]

        hplc_data = nxs.new_class(integration_grp, "hplc", "NXdata")
        hplc_data.attrs["title"] = "Chromatogram"
        sum_ds = hplc_data.create_dataset("sum", data=numpy.ascontiguousarray(integrate1_result.intensity.sum(axis=-1), dtype=numpy.float32))
        sum_ds.attrs["interpretation"] = "spectrum"
        sum_ds.attrs["long_name"] = "Summed Intensity"
        hplc_data["frame_ids"] = frame_ds
        hplc_data.attrs["signal"] = "sum"
        hplc_data.attrs["axes"] = "frame_ids"

        if integrate1_result.spottiness is not None and integrate1_result.spottiness.size:
            spottiness = numpy.ascontiguousarray(integrate1_result.spottiness, dtype=numpy.float32)
            self.to_memcached["spottiness"] = spottiness
            aniso_data = nxs.new_class(integration_grp, "anisotropy", "NXdata")
            aniso_data.attrs["title"] = "Anisotropy"
            aniso_data["frame_ids"] = frame_ds
            spot_ds = aniso_data.create_dataset("spottiness", data=spottiness)
            spot_ds.attrs["interpretation"] = "spectrum"
            spot_ds.attrs["long_name"] = "Spottiness (azimuthal heterogeneity)"
            spot_ds.attrs["formula"] = "sqrt(sum_q(I(q)*variance_azim(q)/signal(q)**2)/sum_q(I(q)))"
            spot_ds.attrs["comment"] = ("Ratio of the azimuthal variance actually measured to the one expected "
                                        "from the signal itself. Grows with any anisotropy of the scattering: "
                                        "meniscus in the capillary, parasitic scattering, crystallites... "
                                        "Frames departing from the baseline of this curve are to be masked out.")
            aniso_data.attrs["auxiliary_signals"] = ["spottiness"]
            self.output["spottiness_median"] = float(numpy.median(spottiness))
            self.output["spottiness_max"] = float(spottiness.max())
            median = numpy.median(integrate1_result.spottiness)
            mad = numpy.median(abs(integrate1_result.spottiness-median))
            threshold = max(median + self.spot_thres * mad, 1.1 * median)
            self.valid_frames = integrate1_result.spottiness < max(median + self.spot_thres * mad, 1.1 * median)
            aniso_data.create_dataset("isotropic", data=self.valid_frames).attrs["interpretation"] = "spectrum"
            aniso_data.create_dataset("median", data=numpy.zeros(self.nb_frames, "float32") + median).attrs["interpretation"] = "spectrum"
            aniso_data.create_dataset("threshold", data=numpy.zeros(self.nb_frames, "float32") + threshold).attrs["interpretation"] = "spectrum"
            aniso_data.attrs["signal"] = "spottiness"
            aniso_data.attrs["axes"] = "frame_ids"
            aniso_data.attrs["auxiliary_signals"] = ["threshold", "median"]
        else:
            # Without spottiness, all frames are considered as valid
            self.valid_frames = numpy.ones(self.nb_frames, dtype=bool)

        if self.input.get("hplc_mode"):
            entry_grp.attrs["default"] = posixpath.relpath(hplc_data.name, entry_grp.name)
            integration_grp.attrs["default"] = posixpath.relpath(hplc_data.name, integration_grp.name)
            self.log_warning("HPLC mode detected, stopping after frame per frame integration")
            return
        # IF in HPLC mode, TOP HERE !
        integration_grp.attrs["default"] = posixpath.relpath(integration_data.name, integration_grp.name)


    # Process 2: renormalize curves based on smoothed beam-stop diode values (& updated variance)
        renormalize_grp = nxs.new_class(entry_grp, "2_renormalize", "NXprocess")
        renormalize_result = self.process2_renormalize(integrate1_result, nxs, renormalize_grp)

        q = numpy.ascontiguousarray(renormalize_result.radial, numpy.float32)
        I = numpy.ascontiguousarray(renormalize_result.intensity, dtype=numpy.float32)
        sigma = numpy.ascontiguousarray(renormalize_result.sigma, dtype=numpy.float32)

        self.to_memcached[radial_unit] = q
        self.to_memcached["I"] = I
        self.to_memcached["sigma"] = sigma

        renormalize_grp["sequence_index"] = self.seq()
        renormalize_grp["program"] = "dahu.plugins.bm29.integrate"
        renormalize_grp["version"] = __version__
        renormalize_grp["date"] = get_isotime()
        cfg_grp = nxs.new_class(renormalize_grp, "configuration", "NXnote")
        cfg_grp.create_dataset("Smoothing", data='"linear"')
        cfg_grp.create_dataset("format", data="text/json")
        renormalize_data = nxs.new_class(renormalize_grp, "result", "NXdata")
        renormalize_grp.attrs["title"] = str(self.sample)

        q_ds = renormalize_data.create_dataset(radial_unit, data=q)
        q_ds.attrs["units"] = unit_name
        q_ds.attrs["long_name"] = "Scattering vector q (nm⁻¹)"

        int_ds = renormalize_data.create_dataset("I", data=I)
        std_ds = renormalize_data.create_dataset("errors", data=sigma)
        renormalize_data.attrs["signal"] = "I"
        renormalize_data.attrs["axes"] = [".", radial_unit]
        renormalize_data.attrs["SILX_style"] = SAXS_STYLE

        int_ds.attrs["interpretation"] = "spectrum"
        int_ds.attrs["units"] = "arbitrary"
        int_ds.attrs["long_name"] = "Intensity (absolute, normalized on water)"
        # int_ds.attrs["uncertainties"] = "errors" This does not work
        int_ds.attrs["scale"] = "log"
        std_ds.attrs["interpretation"] = "spectrum"

        if renormalize_result.accumulators is not None:
            acc = renormalize_result.accumulators
            acc_grp = nxs.new_class(renormalize_grp, "accumulators", "NXcollection")
            acc_grp.attrs["comment"] = ("Unreduced sums of the azimuthal integration, one line per frame. "
                                        "The intensity of a set of frames is obtained without re-integrating "
                                        "anything: sum_signal.sum(axis=0)/sum_normalization.sum(axis=0), or by "
                                        "rebuilding Integrate1dResult objects and merging them with `union`.")
            acc_grp[radial_unit] = q_ds
            acc_grp["frame_ids"] = frame_ds
            # sum_normalization2 and count are needed to rebuild an Integrate1dResult (i.e. for `union`)
            datasets = [("sum_signal", acc.sum_signal, "Σᵢ signalᵢ"),
                        ("sum_normalization", acc.sum_normalization, "Σᵢ normalizationᵢ"),
                        ("sum_normalization2", acc.sum_normalization2, "Σᵢ normalizationᵢ²"),
                        ("sum_variance_azimuthal", acc.sum_variance_azimuthal, "Σᵢ varianceᵢ, azimuthal error model"),
                        ("count", acc.count, "Σᵢ pixel countᵢ")]
            if acc.sum_variance_poisson is not None:
                datasets.append(("sum_variance_poisson", acc.sum_variance_poisson,
                                 "Σᵢ varianceᵢ, poissonian error model"))
            for name, data, long_name in datasets:
                acc_ds = acc_grp.create_dataset(name, data=numpy.ascontiguousarray(data, dtype=numpy.float32), **cmp_float)
                acc_ds.attrs["interpretation"] = "spectrum"
                acc_ds.attrs["long_name"] = long_name
            if acc.sum_variance_poisson is None:
                # Without pixel splitting every coefficient is 1, hence the poissonian
                # variance of a bin is simply the sum of the signal it contains.
                acc_grp["sum_variance_poisson"] = acc_grp["sum_signal"]

        renormalize_grp.attrs["default"] = posixpath.relpath(renormalize_data.name, renormalize_grp.name)

    # Process 3: Freesas cormap
        cormap_grp = nxs.new_class(entry_grp, "3_correlation_mapping", "NXprocess")
        cormap_grp["sequence_index"] = self.seq()
        cormap_grp["program"] = "freesas.cormap"
        cormap_grp["version"] = freesas.version
        cormap_grp["date"] = get_isotime()
        cormap_data = nxs.new_class(cormap_grp, "result", "NXdata")
        cormap_data.attrs["SILX_style"] = NORMAL_STYLE
        cfg_grp = nxs.new_class(cormap_grp, "configuration", "NXcollection")

        fidelity_abs = self.input.get("fidelity_abs", 0)
        fidelity_rel = self.input.get("fidelity_rel", 0)
        cfg_grp["fidelity_abs"] = fidelity_abs
        cfg_grp["fidelity_rel"] = fidelity_rel

    # Stage 3 processing
        cormap_result = self.process3_cormap(integrate1_result.intensity, fidelity_abs, fidelity_rel)
        cormap_data.attrs["signal"] = "probability"
        cormap_ds = cormap_data.create_dataset("probability", data=cormap_result.probability)
        cormap_ds.attrs["interpretation"] = "image"
        cormap_ds.attrs["long_name"] = "Probability to be the same"

        count_ds = cormap_data.create_dataset("count", data=cormap_result.count)
        count_ds.attrs["interpretation"] = "image"
        count_ds.attrs["long_name"] = "Longest sequence where curves do not cross each other"

        to_merge_ds = cormap_data.create_dataset("to_merge", data=numpy.arange(*cormap_result.tomerge, dtype=numpy.uint16))
        to_merge_ds.attrs["long_name"] = "Index of equivalent frames"
        cormap_grp.attrs["default"] = posixpath.relpath(cormap_data.name, cormap_grp.name)
        if self.ispyb.url:
            self.to_pyarch["merged"] = cormap_result.tomerge

    # Process 4: Average together diffierent frames from a time-sery
        average_grp = nxs.new_class(entry_grp, "4_time_average", "NXprocess")
        average_grp["sequence_index"] = self.seq()
        average_grp["program"] = fully_qualified_name(self.__class__)
        average_grp["version"] = __version__
        average_data = nxs.new_class(average_grp, "result", "NXdata")
        average_data.attrs["SILX_style"] = SAXS_STYLE
        average_data.attrs["signal"] = "I"
        average_data.attrs["axes"] = [radial_unit]

    # Stage 4 merging
        res3 = self.process4_merge(renormalize_result, cormap_result.tomerge)

        Iavg = numpy.ascontiguousarray(res3.intensity, dtype=numpy.float32)
        sigma_avg = numpy.ascontiguousarray(res3.sem, dtype=numpy.float32)
        norm = numpy.ascontiguousarray(res3.sum_normalization, dtype=numpy.float32)

        int_avg_ds = average_data.create_dataset("I", data=Iavg)
        int_avg_ds.attrs["interpretation"] = "spectrum"
        int_avg_ds.attrs["formula"] = "sum_i(sum_signal_i))/sum_i(sum_normalization_i)"
        int_avg_ds.attrs["units"] = "arbitrary"
        int_avg_ds.attrs["long_name"] = "Intensity (absolute, normalized on water)"

        int_std_ds = average_data.create_dataset("errors", data=sigma_avg)
        int_std_ds.attrs["interpretation"] = "spectrum"
        int_std_ds.attrs["formula"] = "sqrt(sum_i(sum_variance_i))/sum_i(sum_normalization_i)"
        int_std_ds.attrs["method"] = "Propagated error from weighted mean assuming poissonian behavour of every data-point"
        int_nrm_ds = average_data.create_dataset("normalization", data=norm)
        int_nrm_ds.attrs["formula"] = "sum_i(normalization_i))"
        average_grp.attrs["default"] = posixpath.relpath(average_data.name, average_grp.name)

        if self.ispyb.url:
            self.to_pyarch["avg"] = res3

        _, self.to_memcached["I_avg"], self.to_memcached["sigma_avg"] = res3
        ai2_q_ds = average_data.create_dataset(radial_unit,
                                           data=numpy.ascontiguousarray(res3.radial, dtype=numpy.float32))
        ai2_q_ds.attrs["units"] = unit_name
        ai2_q_ds.attrs["long_name"] = "Scattering vector q (nm⁻¹)"

        # Provide also accumulators:
        accu2_grp = nxs.new_class(average_grp, "accumulators", "NXcollection")
        accu2_grp.attrs["comment"] = ("Unreduced sums of the renormalized azimuthal integration, summed over "
                                      "the merged frames (listed in `merged`). The averaged intensity is "
                                      "sum_signal/sum_normalization and its uncertainty "
                                      "sqrt(sum_variance)/sum_normalization")
        accu2_grp.attrs["error_model"] = res3.error_model.name
        accu2_grp[radial_unit] = ai2_q_ds
        accu2_grp["merged"] = numpy.arange(self.nb_frames)[slice(*cormap_result.tomerge)]
        # sum_normalization2 and count are needed to rebuild an Integrate1dResult (i.e. for `union`)
        datasets = [("sum_signal", res3.sum_signal, "Σᵢ signalᵢ"),
                    ("sum_normalization", res3.sum_normalization, "Σᵢ normalizationᵢ"),
                    ("sum_normalization2", res3.sum_normalization2, "Σᵢ normalizationᵢ²"),
                    ("sum_variance", res3.sum_variance, "Σᵢ varianceᵢ, Poissonnian error-model + diode noise"),
                    ("count", res3.count, "Σᵢ pixel countᵢ")]
        for name, data, long_name in datasets:
            acc_ds = accu2_grp.create_dataset(name, data=numpy.ascontiguousarray(data, dtype=numpy.float32), **cmp_float)
            acc_ds.attrs["interpretation"] = "spectrum"
            acc_ds.attrs["long_name"] = long_name

        entry_grp.attrs["default"] = posixpath.relpath(average_data.name, entry_grp.name)


    def process1_integration(self, data):
        "First step of the processing, integrate all frames, return a IntegrationResult namedtuple"
        logger.debug("in process1_integration")
        intensity = numpy.empty((self.nb_frames, self.npt), dtype=numpy.float32)
        sigma = numpy.empty((self.nb_frames, self.npt), dtype=numpy.float32)
        raw = []
        if self.compute_spottiness:
            shape = (self.nb_frames, self.npt)
            spottiness = numpy.zeros(self.nb_frames, dtype=numpy.float32)
            accumulators = Accumulators(sum_signal=numpy.zeros(shape, dtype=numpy.float32),
                                        sum_normalization=numpy.zeros(shape, dtype=numpy.float32),
                                        sum_normalization2=numpy.zeros(shape, dtype=numpy.float32),
                                        sum_variance_azimuthal=numpy.zeros(shape, dtype=numpy.float32),
                                        count=numpy.zeros(shape, dtype=numpy.float32),
                                        # redundant with sum_signal unless pixels are split
                                        sum_variance_poisson=None if method.split == "no" else numpy.zeros(shape, dtype=numpy.float32))
        else:
            accumulators = spottiness = None
        for idx, (i1, frame) in enumerate(zip(self.monitor_values, data)):
            res = self.ai._integrate1d_ng(frame, self.npt,
                                          normalization_factor=i1 * self.scale_factor,
                                          variance = numpy.maximum(0, frame),
                                          polarization_factor=polarization_factor,
                                          unit=self.unit,
                                          radial_range=self.q_range,
                                          safe=False,
                                          correctSolidAngle=self.correct_solidangle,
                                          method=method)
            if self.q_scale != "linear":
                res = res.linearize_radial()
            intensity[idx] = res.intensity
            sigma[idx] = res.sigma
            raw.append(res)
            if spottiness is not None:
                # A second integration is needed: the azimuthal error model provides the
                # scatter of the pixels within each ring, which the poissonian one does not.
                try:
                    azim = self.ai._integrate1d_ng(frame, self.npt,
                                                   normalization_factor=i1 * self.scale_factor,
                                                   error_model="azimuthal",
                                                   polarization_factor=polarization_factor,
                                                   unit=self.unit,
                                                   radial_range=self.q_range,
                                                   safe=False,
                                                   correctSolidAngle=self.correct_solidangle,
                                                   method=method)
                    if self.q_scale != "linear":
                        azim = azim.linearize_radial()
                    spottiness[idx] = calc_spottiness(azim)
                    accumulators.sum_signal[idx] = azim.sum_signal
                    accumulators.sum_normalization[idx] = azim.sum_normalization
                    accumulators.sum_normalization2[idx] = azim.sum_normalization2
                    accumulators.sum_variance_azimuthal[idx] = azim.sum_variance
                    accumulators.count[idx] = azim.count
                    if accumulators.sum_variance_poisson is not None:
                        accumulators.sum_variance_poisson[idx] = res.sum_variance
                except Exception as err:
                    self.log_warning(f"Unable to perform the azimuthal integration, disabling it. {type(err)}: {err}")
                    spottiness = accumulators = None
            if self.ispyb.url:
                self.to_pyarch[idx] = res
        if len(self.monitor_values) == 0 or len(data)==0:
            self.log_error(f"No frame iterated over in process1_integration! len(frames): {len(data)} len(monitor): {len(self.monitor_values)}", do_raise=False)
            radial = numpy.zeros(self.npt, dtype=numpy.float32)
            if self.q_scale != "linear":
                # No result to take the unit from: arcsinh(q.nm) linearizes into q in nm⁻¹
                self.unit = pyFAI.units.to_unit("q_nm^-1")
        else:
            radial = res.radial
            if self.q_scale != "linear":
                # The radial axis was linearized: from now on the unit is the linear one
                self.unit = res.unit
        return IntegrationResult(radial, intensity, sigma, spottiness, accumulators, raw)

    def process2_renormalize(self,
                             result:IntegrationResult,
                             nxs: Nexus=None,
                             group: h5py.Group=None):
        """When in sample-changer mode:
        renormalize intensities and sem based on the the
        linear regression of the diode values.
        Inject the variance of the diode into the corresponding array.
        """
        diode = self.monitor_values
        mask = self.valid_frames
        linreg = scipy.stats.linregress(self.frame_ids[mask], diode[mask])
        smooth_diode = linreg.slope * self.frame_ids + linreg.intercept
        delta2 = (diode-smooth_diode)**2
        delta2 = delta2[mask]
        nb_valid = sum(mask)
        if nb_valid<3:
            self.log_warning(f"Limited number of valid frames found! Investigate ({nb_valid})")
            var_diode = delta2.mean()
        else:
            var_diode = delta2.sum() / (nb_valid -2)
        if nxs is not None and group is not None:
            nrm_grp = nxs.new_class(group, "diode", "NXdata")
            diode_ds = nrm_grp.create_dataset("raw", data=diode.astype("float32"))
            diode_ds.attrs["interpretation"] = "spectrum"
            diode_ds.attrs["long_name"] = "Beam-stop diode intensity"
            diode_ds.attrs["units"] = "A"
            smooth_ds = nrm_grp.create_dataset("smooth", data=smooth_diode.astype("float32"))
            smooth_ds.attrs["interpretation"] = "spectrum"
            smooth_ds.attrs["formula"] = "linear regression"
            smooth_ds.attrs["units"] = "A"
            smooth_err_ds = nrm_grp.create_dataset("smooth_errors", data=numpy.sqrt(var_diode)+numpy.zeros(self.nb_frames, "float32"))
            smooth_err_ds.attrs["interpretation"] = "spectrum"
            smooth_err_ds.attrs["formula"] = "Incertainty on the smoothed diode value"
            smooth_err_ds.attrs["units"] = "A"
            frame_ds = nrm_grp.create_dataset("frame_idx", data=self.frame_ids)
            frame_ds.attrs["interpretation"] = "spectrum"
            frame_ds.attrs["long_name"] = "Frame number"
            nrm_grp.attrs["axes"] = "frame_idx"
            nrm_grp.attrs["signal"] = "raw"
            nrm_grp.attrs["auxiliary_signals"] = ["smooth"]
            nrm_grp.attrs["title"] = "Renormalization"

        for idx, azim in enumerate(result.raw_results):
            azim.renormalize(smooth_diode[idx] * self.scale_factor,
                             copy=False)
            azim._sum_variance += (var_diode/smooth_diode[idx]**2) * azim.sum_signal**2
            # Nota: r.sem is correct but r.std is wrong !
            # see: https://github.com/silx-kit/pyFAI/issues/2955
            azim.__recalculate_means__()
            accumulators = result.accumulators
            if accumulators is not None:
                # `renormalize` scales sum_normalization by the ratio and
                # sum_normalization2 by its square; count is left untouched.
                accumulators.sum_normalization[idx] = azim.sum_normalization
                accumulators.sum_normalization2[idx] = azim.sum_normalization2
                # accumulators.sum_variance_azimuthal[idx] = azim.sum_variance
                if accumulators.sum_variance_poisson is not None:
                    accumulators.sum_variance_poisson[idx] = azim.sum_variance
            result.intensity[idx] = azim.intensity
            result.sigma[idx] = azim.sem
        return result # Modified in place !

    def process3_cormap(self, curves, fidelity_abs, fidelity_rel, spottiness=None):
        "Take the integrated data as input, returns a CormapResult namedtuple"
        logger.debug("in process2_cormap")
        count = numpy.empty((self.nb_frames, self.nb_frames), dtype=numpy.uint16)
        proba = numpy.empty((self.nb_frames, self.nb_frames), dtype=numpy.float32)
        for i in range(self.nb_frames):
            if not self.valid_frames[i]:
                # Discard this frame !
                proba[i, :] = 0.0
                proba[:, i] = 0.0
                count[:, i] = 65535
                count[i, :] = 65535
            else:
                proba[i, i] = 1.0
                count[i, i] = 0
                for j in range(i):
                    if self.valid_frames[j]:
                        res = freesas.cormap.gof(curves[i], curves[j])
                        proba[i, j] = proba[j, i] = res.P
                        count[i, j] = count[j, i] = res.c

        tomerge = get_equivalent_frames(proba, fidelity_abs, fidelity_rel)
        return CormapResult(proba, count, tomerge)

    def process4_merge(self, result:IntegrationResult, tomerge:list):
        "Average out the valid results. Return a single IntegrateResult"
        logger.debug("in process4_merge")
        valid_slice = slice(*tomerge)
        valid_results = result.raw_results[valid_slice]
        if len(valid_results)>1:
            out = copy.deepcopy(valid_results[0])
            for other in valid_results[1:]:
                out = out.union(other)
        else:
            out = valid_results[0]
        return out


    def send_to_ispyb(self):
        if self.input.get("hplc_mode") == 0:
            if self.ispyb.url and parse_url(self.ispyb.url).host:
                ispyb = IspybConnector(*self.ispyb)
                ispyb.send_averaged(self.to_pyarch)
            else:
                self.log_warning(f"Not sending to ISPyB: no valid URL {self.ispyb.url}")

    def send_to_icat(self):
        if not (self.ispyb.url and parse_url(self.ispyb.url).host):
            self.log_warning("Not sending to iCat: ISPyB metadata not valid")
            return

        #Some more metadata for iCat, as strings:
        to_icat = copy.copy(self.to_pyarch)
        to_icat["experiment_type"] = "hplc" if self.input.get("hplc_mode") else "sample-changer"
        to_icat["sample"] = self.sample
        to_icat["SAXS_maskFile"] = self.mask
        to_icat["SAXS_waveLength"] = (self.ai.wavelength, "m")
        to_icat["SAXS_normalisation"] = self.normalization_factor
        to_icat["SAXS_diode_currents"] = (self.monitor_values, "A")
        to_icat["SAXS_numberFrames"] = (self.nb_frames)
        to_icat["SAXS_timePerFrame"] = self.input.get("exposure_time", "?")
        to_icat["SAXS_detector_distance"] = (self.ai.dist, "m")
        to_icat["SAXS_pixelSizeX"] = (self.ai.detector.pixel2, "m")
        to_icat["SAXS_pixelSizeY"] = (self.ai.detector.pixel1, "m")
        f2d = self.ai.getFit2D()
        to_icat["SAXS_beam_center_x"] = (f2d["centerX"])
        to_icat["SAXS_beam_center_y"] = (f2d["centerY"])

        metadata = {"scanType": "integration"}
        return send_icat(sample=self.sample.name,
                         raw=os.path.dirname(os.path.dirname(os.path.abspath(self.input_file))),
                         path=os.path.dirname(os.path.abspath(self.output_file)),
                         data=to_icat,
                         dataset = "integrate",
                         gallery=self.ispyb.gallery or os.path.join(os.path.dirname(os.path.abspath(self.output_file)), "gallery"),
                         metadata=metadata)

    def send_to_memcached(self):
        "Send the content of self.to_memcached to the storage"
        dico={}
        key_base = self.output_file
        for k in sorted(self.to_memcached.keys(), key=lambda i:self.to_memcached[i].nbytes):
            key = f"{key_base}_{k}"
            dico[key] = json.dumps(self.to_memcached[k], cls=NumpyEncoder)
        return to_memcached(dico)
