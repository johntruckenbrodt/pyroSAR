###############################################################################
# general GAMMA utilities

# Copyright (c) 2014-2026, the pyroSAR Developers, Stefan Engelhardt.

# This file is part of the pyroSAR Project. It is subject to the
# license terms in the LICENSE.txt file found in the top-level
# directory of this distribution and at
# https://github.com/johntruckenbrodt/pyroSAR/blob/master/LICENSE.txt.
# No part of the pyroSAR project, including this file, may be
# copied, modified, propagated, or distributed except according
# to the terms contained in the LICENSE.txt file.
################################################################################
from __future__ import annotations  # needed for Python<3.14 typing

import math
import os
import re
import string
import codecs
from copy import deepcopy
import subprocess as sp
from datetime import datetime, timedelta
import shutil
import stat

from pyroSAR.examine import ExamineGamma
from spatialist.ancillary import parse_literal, run, list_intersection, dissolve
from spatialist.envi import hdr

from .error import gammaErrorHandler

from typing import Any, Self, TYPE_CHECKING, Literal

if TYPE_CHECKING:
    from types import TracebackType
EXT = dict[Literal['xmin', 'xmax', 'ymin', 'ymax'], int | float]


def do_execute(
        par: dict[str, Any],
        ids: list[str],
        exist_ok: bool
) -> bool:
    """
    small helper function to assess whether a GAMMA command shall be executed.

    Parameters
    ----------
    par
        a dictionary containing all arguments for the command
    ids
        the IDs of the output files
    exist_ok
        allow existing output files?

    Returns
    -------
        execute the command because (a) not all output files exist or (b) existing files are not allowed
    """
    all_exist = all([os.path.isfile(par[x]) for x in ids if par[x] != '-'])
    return (exist_ok and not all_exist) or not exist_ok


class ISPPar(object):
    """
    Reader for ISP parameter files of the GAMMA software package

    This class allows to read all information from files in GAMMA's parameter file format.
    Each key-value pair is parsed and added as an attribute.
    For instance, if the parameter file contains the entry ``sensor:    TSX-1``,
    an attribute named ``sensor`` with the value ``TSX-1`` will be available.

    The values are converted to native Python types, while unit identifiers like 'dB' or 'Hz' are removed.
    Please see the GAMMA reference manual for further information on the actual file format.
    
    Parameters
    ----------
    filename
        the GAMMA parameter file
    
    Examples
    --------
    >>> from pyroSAR.gamma import ISPPar
    >>> with ISPPar('S1A__IW___A_20141115T181801_VH_grd.par') as par:
    ...     print(par) # print an overview of all available metadata
    ...     print(par.keys) # print all parameter names
    ...     for key, value in par.envidict().items():
    ...         print('{0}: {1}'.format(key, value)) # print the ENVI HDR compliant metadata
    """
    
    #: the names of all parameters
    keys: list[str]
    
    _re_kv_pair = re.compile(r'^(\w+):\s*(.+)\s*')
    _re_float_literal = re.compile(r'^[+-]?(?:(\d*\.\d+)|(\d+\.?))(?:[Ee][+-]?\d+)?')
    
    def __init__(self: Self, filename: str) -> None:
        if isinstance(filename, str):
            par_file = open(filename, 'r')
        else:
            par_file = filename
        
        self.keys = ['filetype']
        
        try:
            content = par_file.read().split('\n')
        except UnicodeDecodeError:
            par_file = codecs.open(filename, 'r', encoding='utf-8', errors='ignore')
            content = par_file.read()
            printable = set(string.printable)
            content = filter(lambda x: x in printable, content)
            content = ''.join(list(content)).split('\n')
        finally:
            par_file.close()
        
        if 'Image Parameter File' in content[0]:
            setattr(self, 'filetype', 'isp')
        elif 'DEM/MAP parameter file' in content[0]:
            setattr(self, 'filetype', 'dem')
        else:
            raise RuntimeError('unknown parameter file type')
        
        for line in content:
            match = ISPPar._re_kv_pair.match(line)
            if not match:
                continue  # Skip malformed lines with no key-value pairs
            key = match.group(1)
            items = match.group(2).split()
            if len(items) == 0:
                value = None
            elif len(items) == 1:
                value = parse_literal(items[0])
            else:
                if not ISPPar._re_float_literal.match(items[0]):
                    # Value is a string literal containing whitespace characters
                    value = match.group(2)
                else:
                    # Evaluate each item and stop at the first non-float literal
                    value = []
                    for i in items:
                        match = ISPPar._re_float_literal.match(i)
                        if match:
                            value.append(parse_literal(match.group()))
                        else:
                            # If the first float literal is immediately followed by a non-float literal handle the
                            # first one as singular value, e.g. in '20.0970 dB'
                            if len(value) == 1:
                                value = value[0]
                            break
            self.keys.append(key)
            setattr(self, key, value)
        
        if hasattr(self, 'date'):
            # the date field is rounded to four digits, so only the day is extracted
            # and then the start_time field is added to be more precise and to avoid
            # rounding to 60 s.
            self.date_dt = datetime(*self.date[:3])
            self.date_dt += timedelta(seconds=self.start_time)
            self.date = self.date_dt.strftime('%Y-%m-%dT%H:%M:%S.%f')
    
    def __enter__(self: Self) -> Self:
        return self
    
    def __exit__(
            self,
            exc_type: type[BaseException] | None,
            exc_val: BaseException | None,
            exc_tb: TracebackType | None
    ) -> None:
        return
    
    def __getattr__(self: Self, item: str) -> None:
        # will only be run if object has no attribute item
        raise AttributeError("parameter file has no attribute '{}'".format(item))
    
    def __str__(self: Self) -> str:
        maxlen = len(max(self.keys, key=len)) + 1
        return '\n'.join([
            f"{key}:{(maxlen - len(key)) * ' '}{getattr(self, key)}"
            for key in self.keys
        ])
    
    def envidict(
            self: Self,
            nodata: int | float | None = None
    ) -> dict[str, Any]:
        """
        export relevant metadata to an ENVI HDR file compliant format
        
        Parameters
        ----------
        nodata
            a no data value to write to the HDR file via attribute 'data ignore value'
        
        Returns
        -------
            a dictionary containing attributes translated to ENVI HDR naming
        """
        out = dict(bands=1,
                   header_offset=0,
                   file_type='ENVI Standard',
                   interleave='bsq',
                   sensor_type='Unknown',
                   byte_order=1,
                   wavelength_units='Unknown')
        
        if hasattr(self, 'date'):
            out['acquisition_time'] = self.date + 'Z'
        
        out['samples'] = getattr(self, list_intersection(['width', 'range_samples', 'samples'], self.keys)[0])
        out['lines'] = getattr(self, list_intersection(['nlines', 'azimuth_lines', 'lines'], self.keys)[0])
        
        ###########################################################################################
        
        dtypes_lookup = {'FCOMPLEX': 6, 'FLOAT': 4, 'REAL*4': 4, 'INTEGER*2': 2, 'SHORT': 12}
        dtype = getattr(self, list_intersection(['data_format', 'image_format'], self.keys)[0])
        
        if dtype not in dtypes_lookup.keys():
            raise TypeError('unsupported data type: {}'.format(dtype))
        
        out['data_type'] = dtypes_lookup[dtype]
        
        if out['data_type'] == 6:
            out['complex_function'] = 'Power'
        ###########################################################################################
        
        if nodata is not None:
            out['data_ignore_value'] = nodata
        
        # projections = ['AEAC', 'EQA', 'LCC', 'LCC2', 'OMCH', 'PC', 'PS', 'SCH', 'TM', 'UTM']
        # the corner coordinates are shifted by 1/2 pixel to the Northwest since GAMMA pixel
        # coordinates are defined for the pixel center while in ENVI it is the upper left
        if hasattr(self, 'DEM_projection'):
            if self.DEM_projection == 'UTM':
                hem = 'North' if float(self.false_northing) == 0 else 'South'
                out['map_info'] = ['UTM', '1.0000', '1.0000',
                                   self.corner_east - (abs(self.post_east) / 2),
                                   self.corner_north + (abs(self.post_north) / 2),
                                   str(abs(float(self.post_east))),
                                   str(abs(float(self.post_north))),
                                   self.projection_zone, hem, 'WGS-84', 'units=Meters']
            elif self.DEM_projection == 'EQA':
                out['map_info'] = ['Geographic Lat/Lon', '1.0000', '1.0000',
                                   self.corner_lon - (abs(self.post_lon) / 2),
                                   self.corner_lat + (abs(self.post_lat) / 2),
                                   str(abs(float(self.post_lon))),
                                   str(abs(float(self.post_lat))),
                                   'WGS-84', 'units=Degrees']
            elif self.DEM_projection == 'PS':
                if self.projection_name == 'WGS 84 / Antarctic Polar Stereographic':
                    out['map_info'] = [
                        'EPSG:3031 - WGS 84 / Antarctic Polar Stereographic',
                        '1.0000',
                        '1.0000',
                        self.corner_east - (abs(self.post_east) / 2),
                        self.corner_north + (abs(self.post_north) / 2),
                        str(abs(float(self.post_east))),
                        str(abs(float(self.post_north))),
                        'WGS-84',
                        'units=Meters',
                    ]
                elif self.projection_name == 'WGS 84 / Arctic Polar Stereographic':
                    out['map_info'] = [
                        'EPSG:3995 - WGS 84 / Arctic Polar Stereographic',
                        '1.0000',
                        '1.0000',
                        self.corner_east - (abs(self.post_east) / 2),
                        self.corner_north + (abs(self.post_north) / 2),
                        str(abs(float(self.post_east))),
                        str(abs(float(self.post_north))),
                        'WGS-84',
                        'units=Meters',
                    ]
                else:
                    raise RuntimeError(
                        f'unsupported projection: "{self.DEM_projection}; {self.projection_name}". The projection name "{self.projection_name}" was not recognised. Expected projection names are "WGS 84 / Arctic Polar Stereographic" and "WGS 84 / Antarctic Polar Stereographic". Add support for the required projection name as an ENVI map info output in gamma.auxil.ISPPar.envidict.'
                    )
            else:
                raise RuntimeError(
                    f'unsupported projection: "{self.DEM_projection}; {self.projection_name}". To resolve, create an ENVI map info output for this projection in gamma.auxil.ISPPar.envidict.'
                )
        return out


class Namespace(object):
    """
    GAMMA file name handler. This improves managing the many files names
    handled when processing with GAMMA.
    
    Parameters
    ----------
    directory
        the directory path where files shall be written.
    basename
        the product basename as returned by
        :meth:`pyroSAR.drivers.ID.outname_base`
    
    Examples
    --------
    >>> n = Namespace(directory='/path', basename='S1A__IW___A_20180829T170631')
    >>> print(n.pix_geo)
    '-'
    >>> n.appreciate(['pix_geo'])
    >>> print(n.pix_geo)
    '/path/S1A__IW___A_20180829T170631_pix_geo'
    """
    
    def __init__(self: Self, directory: str, basename: str) -> None:
        self.__base = basename
        self.__outdir = directory
        self.__reg = []
    
    def __getitem__(self, item: str) -> str:
        item = str(item).replace('.', '_')
        return self.get(item)
    
    def __getattr__(self, item: str) -> str:
        # will only be run if object has no attribute item
        return '-'
    
    def appreciate(self, keys: list[str]) -> None:
        """

        Parameters
        ----------
        keys
            the file IDs
        """
        for key in keys:
            setattr(
                self,
                key.replace('.', '_'),
                os.path.join(self.__outdir, self.__base + '_' + key)
            )
            if key not in self.__reg:
                self.__reg.append(key.replace('.', '_'))
    
    def depreciate(self, keys: list[str]) -> None:
        """

        Parameters
        ----------
        keys
            the file IDs
        """
        for key in keys:
            setattr(self, key.replace('.', '_'), '-')
            if key not in self.__reg:
                self.__reg.append(key.replace('.', '_'))
    
    def getall(self: Self) -> dict[str, str]:
        out = {}
        for key in self.__reg:
            out[key] = getattr(self, key)
        return out
    
    def select(self, selection: list[str]) -> list[str]:
        return [getattr(self, key) for key in selection]
    
    def isregistered(self, key: str) -> bool:
        return key in self.__reg
    
    def isappreciated(self, key: str) -> bool:
        if self.isregistered(key):
            if self.get(key) != '-':
                return True
        return False
    
    def isfile(self, key: str) -> bool:
        return hasattr(self, key) and os.path.isfile(getattr(self, key))
    
    def get(self, key: str) -> str:
        return getattr(self, key)


def par2hdr(
        parfile: str,
        hdrfile: str,
        modifications: dict[str, Any] | None = None,
        nodata: int | float | None = None
) -> None:
    """
    Create an ENVI HDR file from a GAMMA PAR file
    
    Parameters
    ----------
    parfile
        the GAMMA parfile
    hdrfile
        the ENVI HDR file
    modifications
        a dictionary containing value deviations to write to the HDR file
    nodata
        a no data value to write to the HDR file via attribute 'data ignore value'

    Examples
    --------
    >>> from pyroSAR.gamma.auxil import par2hdr
    >>> par2hdr('dem_seg.par', 'inc.hdr')
    # write a HDR file for byte data based on a parfile of float data
    >>> par2hdr('dem_seg.par', 'ls_map.hdr', modifications={'data_type': 1})
    
    See Also
    --------
    :class:`spatialist.envi.HDRobject`
    :func:`spatialist.envi.hdr`
    """
    
    with ISPPar(parfile) as par:
        items = par.envidict(nodata)
        if modifications is not None:
            items.update(modifications)
        hdr(items, hdrfile)


def process(
        cmd: list[str],
        outdir: str | None = None,
        logfile: str | None = None,
        logpath: str | None = None,
        inlist: list[str] | None = None,
        void: bool = True,
        shellscript: str | None = None
) -> tuple[str, str] | None:
    """
    wrapper function to execute GAMMA commands via module :mod:`subprocess`

    Parameters
    ----------
    cmd
        The command line arguments.
    outdir
        The directory to execute the command in. This directory is also set
        as environment variable in `shellscript`.
    logfile
        A file to write the command log to. Overrides parameter `logpath`.
    logpath
        A directory to write logfiles to. The file will be named
        {GAMMA command}.log, e.g. gc_map.log.
        Ignored if `logfile` is specified.
    inlist
        A list of values, which is passed as interactive inputs via `stdin`.
    void
        Return the `stdout` and `stderr` messages?
    shellscript
        A file to write the GAMMA commands to in shell format.

    Returns
    -------
        the stdout and stderr messages if void is False, otherwise None
    """
    # strip default value hyphens from the end of the command
    cmd = deepcopy(cmd)
    while cmd[-1] == '-':
        cmd.pop()
    
    if logfile is not None:
        log = logfile
    else:
        log = os.path.join(logpath, os.path.basename(cmd[0]) + '.log') if logpath else None
    
    # examine the GAMMA installation
    gamma = ExamineGamma()
    gamma_home = gamma.home
    gamma_gdal_config = gamma.gdal_config
    
    # create an environment containing the locations of all
    # GAMMA submodules to be passed to the subprocess calls
    gammaenv = os.environ.copy()
    gammaenv['GAMMA_HOME'] = gamma_home
    gammaenv.setdefault('PATH', os.defpath)
    
    returncode, out, err = run(
        [gamma_gdal_config, '--datadir'],
        void=False
    )
    gammaenv['GDAL_DATA'] = out.strip()
    
    for module in ['DIFF', 'DISP', 'IPTA', 'ISP', 'LAT']:
        loc = os.path.join(gammaenv['GAMMA_HOME'], module)
        if os.path.isdir(loc):
            gammaenv[module + '_HOME'] = loc
            for submodule in ['bin', 'scripts']:
                subloc = os.path.join(loc, submodule)
                if os.path.isdir(subloc):
                    gammaenv['PATH'] += os.pathsep + subloc
    
    # determine the working directory of the subprocess
    cwd = os.path.abspath(outdir) if outdir is not None else os.getcwd()

    # resolve explicit relative executable paths against the working
    # directory of the subprocess
    command = cmd[0]
    if os.path.dirname(command):
        command = os.path.join(cwd, command)

    # resolve relative PATH entries against the working directory
    # of the subprocess
    search_path = os.pathsep.join(
        os.path.join(cwd, x)
        for x in gammaenv['PATH'].split(os.pathsep)
    )

    # locate the executable using the GAMMA subprocess environment
    executable = shutil.which(command, path=search_path)

    if executable is None:
        raise FileNotFoundError(
            f'GAMMA executable not found: {cmd[0]}'
        )

    # reject executables with setuid or setgid permission bits
    check_executable_permissions(executable)

    # ensure that the executable whose permissions were checked
    # is also the one passed to the subprocess
    cmd[0] = executable
    
    # write the command to a shell script
    if shellscript is not None:
        if not os.path.isfile(shellscript):
            # create an empty file
            with open(shellscript, 'w') as init:
                pass
        line = ' '.join([str(x) for x in dissolve(cmd)])
        if inlist is not None:
            line += ' <<< $"{}"'.format('\n'.join([str(x) for x in inlist]) + '\n')
        with open(shellscript, 'r+') as sh:
            content = sh.read()
            sh.seek(0)
            disclaimer = 'This script was created automatically by pyroSAR'
            is_new = re.search(disclaimer, content) is None
            if is_new:
                ts = datetime.now().strftime('%a %b %d %H:%M:%S %Y')
                sh.write(f'# {disclaimer} on {ts}\n\n')
                sh.write('GAMMA_HOME={}\n\n'.format(gamma_home))
                sh.write(content)
            line = line.replace(gamma_home, '$GAMMA_HOME')
            if outdir is not None:
                line = line.replace(outdir, '$OUTDIR')
                outdirs = re.findall('OUTDIR=(.*)\n', content)
                if len(outdirs) == 0 or outdir != outdirs[-1]:
                    line = f"OUTDIR={outdir}\n\n{line}"
            sh.seek(0, 2)  # set pointer to the end of the file
            sh.write(line + '\n\n')
    
    # execute the command
    returncode, out, err = run(cmd, outdir=outdir, logfile=log, inlist=inlist,
                               void=False, errorpass=True, env=gammaenv)
    gammaErrorHandler(returncode, out, err)
    if not void:
        return out, err

def check_executable_permissions(executable: str) -> None:
    """
    Check whether an executable has the setuid or setgid permission bit set.

    These permission bits may prevent the dynamic linker from honoring
    the LD_LIBRARY_PATH environment variable and are therefore not
    supported for GAMMA executables used within pyroSAR.

    Parameters
    ----------
    executable
        The path to the executable.

    Raises
    ------
    PermissionError
        If either the setuid or setgid permission bit is set.
    """
    mode = os.stat(executable).st_mode

    if mode & (stat.S_ISUID | stat.S_ISGID):
        raise PermissionError(
            f'GAMMA executable has setuid/setgid permissions: {executable}. '
            'These permissions may prevent the use of LD_LIBRARY_PATH '
            'and are therefore not supported by pyroSAR. '
            'Please contact the file owner or system administrator '
            'to correct the permissions.'
        )



def slc_corners(parfile: str) -> EXT:
    """
    extract the corner coordinates of a SAR scene

    Parameters
    ----------
    parfile
        the GAMMA parameter file to read coordinates from

    Returns
    -------
        an extent dictionary
    """
    out, err = process(cmd=['SLC_corners', parfile], void=False)
    
    pts = {}
    pattern = r'-?[0-9]+\.[0-9]+'
    for line in out.split('\n'):
        if line.startswith('min. latitude'):
            pts['ymin'], pts['ymax'] = [float(x) for x in
                                        re.findall(pattern, line)]
        elif line.startswith('min. longitude'):
            pts['xmin'], pts['xmax'] = [float(x) for x in
                                        re.findall(pattern, line)]
    return pts


class Spacing(object):
    """
    Compute multilooking factors and pixel spacings from an ISPPar
    object for a defined ground range target pixel spacing.

    Parameters
    ----------
    par
        the ISP parameter file
    spacing
        the target pixel spacing in ground range
    """
    
    def __init__(
            self: Self,
            par: str | ISPPar,
            spacing: int | float | Literal['automatic'] = 'automatic'
    ) -> None:
        # compute ground range pixel spacing
        par = par if isinstance(par, ISPPar) else ISPPar(par)
        self.groundRangePS = par.range_pixel_spacing / (math.sin(math.radians(par.incidence_angle)))
        # compute initial multilooking factors
        if spacing == 'automatic':
            if self.groundRangePS > par.azimuth_pixel_spacing:
                ratio = self.groundRangePS / par.azimuth_pixel_spacing
                self.rlks = 1
                self.azlks = int(round(ratio))
            else:
                ratio = par.azimuth_pixel_spacing / self.groundRangePS
                self.rlks = int(round(ratio))
                self.azlks = 1
        else:
            self.rlks = int(round(float(spacing) / self.groundRangePS))
            self.azlks = int(round(float(spacing) / par.azimuth_pixel_spacing))


class UTM(object):
    """
    convert a gamma parameter file corner coordinate from EQA to UTM
    
    Parameters
    ----------
    parfile
        the GAMMA parameter file to read the coordinate from
    
    Example
    -------
    
    >>> from pyroSAR.gamma import UTM
    >>> print(UTM('gamma.par').zone)
    """
    
    def __init__(self, parfile: str) -> None:
        par = ISPPar(parfile)
        inlist = ['WGS84', 1, 'EQA', par.corner_lon, par.corner_lat, '', 'WGS84', 1, 'UTM', '']
        inlist = map(str, inlist)
        proc = sp.Popen(['coord_trans'], stdin=sp.PIPE, stdout=sp.PIPE, stderr=sp.PIPE,
                        universal_newlines=True, shell=False)
        out, err = proc.communicate(''.join([x + '\n' for x in inlist]))
        out = [x for x in filter(None, out.split('\n')) if ':' in x]
        
        self.meta = dict()
        for line in out:
            key, value = re.split(r'\s*:\s*', line)
            value = value.split()
            value = map(parse_literal, value) if len(value) > 1 else value[0]
            self.meta[key] = value
        try:
            self.zone, self.northing, self.easting, self.altitude = \
                self.meta['UTM zone/northing/easting/altitude (m)']
        except KeyError:
            self.zone, self.northing, self.easting = \
                self.meta['UTM zone/northing/easting (m)']
