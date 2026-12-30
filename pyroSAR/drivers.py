###############################################################################
# Reading and Organizing system for SAR images
# Copyright (c) 2016-2026, the pyroSAR Developers.

# This file is part of the pyroSAR Project. It is subject to the
# license terms in the LICENSE.txt file found in the top-level
# directory of this distribution and at
# https://github.com/johntruckenbrodt/pyroSAR/blob/master/LICENSE.txt.
# No part of the pyroSAR project, including this file, may be
# copied, modified, propagated, or distributed except according
# to the terms contained in the LICENSE.txt file.
###############################################################################
"""
This is the core module of package pyroSAR.
It contains the drivers for the different SAR image formats and offers
functionality for retrieving metadata, unpacking images, downloading ancillary files like DEMs and
Orbit State Vector files as well as archiving scenes in a database.
The :class:`ID` class and its subclasses allow easy and standardized access to the metadata of
images from different SAR sensors.
"""
from __future__ import annotations

from builtins import str
from io import BytesIO
from typing import Any, Literal, NoReturn, TypeAlias, Self

import abc
import ast
import math
import os
import re
import shutil
import struct
import operator
import tarfile as tf
import xml.etree.ElementTree as ET
import zipfile as zf
from datetime import datetime, timezone, timedelta
from dateutil.parser import parse as dateparse
from time import strptime, strftime
from statistics import mean, median
from itertools import groupby
from PIL import Image

import progressbar as pb
from osgeo import gdal, osr, ogr
from osgeo.gdalconst import GA_ReadOnly
import numpy as np

from . import S1, patterns
from .ancillary import get_corners, get_geometry
from .config import __LOCAL__
from .ERS import passdb_query, get_resolution_nesz
from .xml_util import getNamespaces

from spatialist.vector import Vector, bbox
from spatialist.auxil import crsConvert
from spatialist.ancillary import parse_literal, finder, multicore

import logging

log = logging.getLogger(__name__)

Number: TypeAlias = int | float
Coordinate: TypeAlias = tuple[float, float]
Coordinates: TypeAlias = list[Coordinate]
MetaDict: TypeAlias = dict[str, Any]
BoundingBox: TypeAlias = dict[Literal['xmin', 'xmax', 'ymin', 'ymax'], int | float]


def identify(scene: str) -> ID:
    """
    identify a SAR scene and return the appropriate metadata handler object

    Parameters
    ----------
    scene
        a file or directory name

    Returns
    -------
        a pyroSAR metadata handler
    
    Examples
    --------

    >>> from pyroSAR import identify
    >>> filename = 'S1A_IW_GRDH_1SDV_20180829T170656_20180829T170721_023464_028DE0_F7BD.zip'
    >>> scene = identify(filename)
    >>> print(scene)
    pyroSAR ID object of type SAFE
    acquisition_mode: IW
    cycleNumber: 148
    frameNumber: 167392
    lines: 16703
    orbit: A
    orbitNumber_abs: 23464
    orbitNumber_rel: 117
    polarizations: ['VV', 'VH']
    product: GRD
    projection: +proj=longlat +datum=WGS84 +no_defs
    samples: 26056
    sensor: S1A
    spacing: (10.0, 10.0)
    start: 20180829T170656
    stop: 20180829T170721
    """
    if not os.path.exists(scene):
        raise OSError("No such file or directory: '{}'".format(scene))
    
    def get_subclasses(c: type[ID]) -> list[type[ID]]:
        subclasses: list[type[ID]] = c.__subclasses__()
        for subclass in subclasses.copy():
            subclasses.extend(get_subclasses(subclass))
        return list(set(subclasses))
    
    for handler in get_subclasses(ID):
        try:
            return handler(scene)
        except Exception:
            pass
    raise RuntimeError('data format not supported')


def identify_many(
        scenes: list[str | ID],
        pbar: bool = False,
        sortkey: str | None = None,
        cores: int = 1
) -> list[ID]:
    """
    wrapper function for returning metadata handlers of all valid scenes in a list,
    similar to function :func:`~pyroSAR.drivers.identify`.

    Parameters
    ----------
    scenes
        the file names of the scenes to be identified
    pbar
        adds a progressbar if True
    sortkey
        sort the handler object list by an attribute
    cores
        the number of cores to parallelize identification
    
    Returns
    -------
        a list of pyroSAR metadata handlers
    
    Examples
    --------
    >>> from pyroSAR import identify_many
    >>> files = finder('/path', ['S1*.zip'])
    >>> ids = identify_many(files, pbar=False, sortkey='start')
    """
    
    def handler(scene: str | ID) -> ID | None:
        if isinstance(scene, ID):
            return scene
        else:
            try:
                id = identify(scene)
                return id
            except RuntimeError:
                return None
            except PermissionError:
                log.warning("Permission denied: '{}'".format(scene))
    
    if cores == 1:
        idlist = []
        if pbar:
            progress = pb.ProgressBar(max_value=len(scenes)).start()
        else:
            progress = None
        for i, scene in enumerate(scenes):
            id = handler(scene)
            idlist.append(id)
            if progress is not None:
                progress.update(i + 1)
        if progress is not None:
            progress.finish()
    else:
        idlist = multicore(function=handler, multiargs={'scene': scenes},
                           pbar=pbar, cores=cores)
    if sortkey is not None:
        idlist.sort(key=operator.attrgetter(sortkey))
    idlist = list(filter(None, idlist))
    return idlist


def filter_processed(
        scenelist: list[ID],
        outdir: str,
        recursive: bool = False
) -> list[ID]:
    """
    Filter a list of pyroSAR objects to those that have not yet been processed and stored in the defined directory.
    The search for processed scenes is either done in the directory only or recursively into subdirectories.
    The scenes must have been processed with pyroSAR in order to follow the right naming scheme.

    Parameters
    ----------
    scenelist
        a list of pyroSAR objects
    outdir
        the processing directory
    recursive
        scan `outdir` recursively into subdirectories?

    Returns
    -------
        a list of those scenes, which have not been processed yet
    """
    return [x for x in scenelist if not x.is_processed(outdir, recursive)]


class ID(object):
    """
    Abstract class for SAR metadata handlers
    """
    
    def __init__(self, metadict: MetaDict) -> None:
        """
        to be called by the __init__methods of the format drivers
        scans a metadata dictionary and registers entries with a standardized name as object attributes
        see __LOCAL__ for standard names. It must be ensured that each of these is actually read by the individual SAR format driver.

        :param metadict: a dictionary containing the metadata attributes of a SAR scene
        """
        self.locals = __LOCAL__
        for item in self.locals:
            setattr(self, item, metadict[item])
    
    def __getattr__(self, item: str) -> Any:
        raise AttributeError("object has no attribute '{}'".format(item))
    
    def __str__(self) -> str:
        lines = [f'pyroSAR ID object of type {self.__class__.__name__}']
        keys = self.locals.copy()
        del keys[keys.index('coordinates')]
        keys.append('extent')
        for item in sorted(keys):
            if item == 'extent':
                with self.bbox() as box:
                    value = box.extent
            else:
                value = getattr(self, item)
            if item == 'projection':
                value = crsConvert(value, 'proj4') \
                    if value is not None else None
            if value == -1:
                value = '<no global value per product>'
            line = f'{item}: {value}'
            lines.append(line)
        return '\n'.join(lines)
    
    def bbox(
            self,
            outname: str | None = None,
            driver: str | None = None,
            overwrite: bool = True,
            buffer: Number | tuple[Number, Number] | None = None
    ) -> Vector | None:
        """
        get the bounding box of a scene. The result is either returned as
        vector object or written to a file.

        Parameters
        ----------
        outname
            the name of the vector file to be written
        driver
            the output file format; needs to be defined if the format cannot
            be auto-detected from the filename extension
        overwrite
            overwrite an existing vector file?
        buffer:
            a buffer to add around `coordinates`. Default None: do not add
            a buffer. A tuple is interpreted as (x buffer, y buffer).

        Returns
        -------
            the vector object if `outname` is None and None otherwise
        
        See Also
        --------
        spatialist.vector.bbox
        """
        if outname is None:
            return bbox(coordinates=self.getCorners(), crs=self.projection,
                        buffer=buffer)
        else:
            bbox(coordinates=self.getCorners(), crs=self.projection,
                 outname=outname, driver=driver, overwrite=overwrite,
                 buffer=buffer)
    
    def geometry(
            self,
            outname: str | None = None,
            driver: str | None = None,
            overwrite: bool = True
    ) -> Vector | None:
        """
        Get the footprint geometry of a scene.
        The result is either returned as a vector object or written to a file.
        Polygons crossing the antimeridian are automatically split into a multipolygon.

        Parameters
        ----------
        outname
            the name of the vector file to be written
        driver
            the output file format; needs to be defined if the format cannot
            be auto-detected from the filename extension
        overwrite
            overwrite an existing vector file?

        Returns
        -------
            the vector object if `outname` is None, None otherwise
        
        See also
        --------
        pyroSAR.ancillary.get_geometry
        spatialist.vector.Vector.write
        """
        if 'coordinates' not in self.meta.keys():
            raise NotImplementedError
        
        vec = get_geometry(coordinates=self.meta['coordinates'],
                           crs=self.projection)
        
        if outname is None:
            return vec
        else:
            vec.write(outfile=outname, driver=driver, overwrite=overwrite)
            vec.close()
            return None
    
    @property
    def compression(self) -> Literal['zip', 'tar'] | None:
        """
        check whether a scene is compressed into a tarfile or zipfile or not at all

        Returns
        -------
            either 'zip', 'tar' or None
        """
        if os.path.isdir(self.scene):
            return None
        elif zf.is_zipfile(self.scene):
            return 'zip'
        elif tf.is_tarfile(self.scene):
            return 'tar'
        else:
            return None
    
    def export2dict(self) -> MetaDict:
        """
        Return the uuid and the metadata that is defined in `self.locals` as a dictionary
        """
        metadata = {item: self.meta[item] for item in self.locals}
        sq_file = os.path.basename(self.file)
        title = os.path.splitext(sq_file)[0]
        metadata['uuid'] = title
        return metadata
    
    def examine(self, include_folders: bool = False) -> None:
        """
        check whether any items in the SAR scene structure (i.e. files/folders) match the regular expression pattern
        defined by the class. On success the item is registered in the object as attribute `file`.

        Parameters
        ----------
        include_folders
            also match folder (or just files)?

        Raises
        -------
        RuntimeError
        """
        files = self.findfiles(self.pattern, include_folders=include_folders)
        if len(files) == 1:
            self.file = files[0]
        elif len(files) == 0:
            raise RuntimeError('scene does not match {} naming convention'.format(type(self).__name__))
        else:
            raise RuntimeError('file ambiguity detected:\n{}'.format('\n'.join(files)))
    
    def findfiles(
            self: Self,
            pattern: str,
            include_folders: bool = False
    ) -> list[str]:
        """
        find files in the scene archive, which match a pattern.

        Parameters
        ----------
        pattern
            the regular expression to match
        include_folders
             also match folders (or just files)?
        
        Returns
        -------
            the matched file name(s)
        
        See Also
        --------
        :func:`spatialist.ancillary.finder`
        """
        foldermode = 1 if include_folders else 0
        
        try:
            files = finder(target=self.scene, matchlist=[pattern],
                           foldermode=foldermode, regex=True)
        except RuntimeError:
            # Return the scene if only a file and not zip
            return [self.scene]
        
        if os.path.isdir(self.scene) \
                and re.search(pattern, os.path.basename(self.scene)) \
                and include_folders:
            files.append(self.scene)
        
        return files
    
    def gdalinfo(self) -> MetaDict:
        """
        read metadata directly from the GDAL SAR image drivers

        Returns
        -------
            the metadata attributes
        """
        files = self.findfiles(r'(?:\.[NE][12]$|DAT_01\.001$|product\.xml|manifest\.safe$)')
        # If only one file return the file in array
        if isinstance(files, str):
            files = [files]
        
        if len(files) == 1:
            prefix = {'zip': '/vsizip/', 'tar': '/vsitar/', None: ''}[self.compression]
            header = files[0]
        elif len(files) > 1:
            raise RuntimeError('file ambiguity detected')
        else:
            raise RuntimeError('file type not supported')
        
        meta: dict[str, Any] = {}
        
        ext_lookup = {'.N1': 'ASAR', '.E1': 'ERS1', '.E2': 'ERS2'}
        extension = os.path.splitext(header)[1]
        if extension in ext_lookup:
            meta['sensor'] = ext_lookup[extension]
            info = gdal.Info(prefix + header, options=gdal.InfoOptions(allMetadata=True, format='json'))
            meta['extra'] = info
        
        img = gdal.Open(prefix + header, GA_ReadOnly)
        gdalmeta = img.GetMetadata()
        meta['samples'], meta['lines'], meta['bands'] = img.RasterXSize, img.RasterYSize, img.RasterCount
        meta['projection'] = img.GetGCPProjection()
        meta['gcps'] = [((x.GCPPixel, x.GCPLine), (x.GCPX, x.GCPY, x.GCPZ)) for x in img.GetGCPs()]
        img = None
        
        for item in gdalmeta:
            entry = [item, parse_literal(gdalmeta[item].strip())]
            
            try:
                entry[1] = self.parse_date(str(entry[1]))
            except ValueError:
                pass
            
            if re.search(pattern='LAT|LONG', string=str(entry[0])):
                entry[1] /= 1000000.
            meta[str(entry[0])] = entry[1]
        return meta
    
    def getCorners(self) -> BoundingBox:
        """
        Get the bounding box corner coordinates.

        For an antimeridian-crossing extent, ``xmin`` is greater than ``xmax``.
        For example, ``xmin=179`` and ``xmax=-179`` represent an extent crossing
        the antimeridian with a width of 2 degrees.

        Returns
        -------
            A dictionary with keys ``xmin``, ``ymin``, ``xmax``, and ``ymax``.
        
        See Also
        --------
        pyroSAR.ancillary.get_corners
        """
        if 'coordinates' not in self.meta:
            raise NotImplementedError
        coordinates = self.meta['coordinates']
        return get_corners(coordinates)
    
    def getFileObj(self, filename: str) -> BytesIO:
        """
        Load a file into a readable file object.

        Parameters
        ----------
        filename
            the name of a file in the scene archive, easiest to get with method :meth:`~ID.findfiles`

        Returns
        -------
            a file pointer object
        """
        return getFileObj(scene=self.scene, filename=filename)
    
    def getGammaImages(self, directory: str | None = None) -> list[str]:
        """
        list all files processed by GAMMA

        Parameters
        ----------
        directory
            the directory to be scanned; if left empty the object attribute `gammadir` is scanned

        Returns
        -------
            the file names of the images processed by GAMMA

        Raises
        -------
        RuntimeError
        """
        if directory is None:
            if hasattr(self, 'gammadir'):
                directory = self.gammadir
            else:
                raise RuntimeError(
                    'directory missing; please provide directory to function or define object attribute "gammadir"')
        return [x for x in finder(directory, [self.outname_base()], regex=True) if
                not re.search(r'\.(?:par|hdr|aux\.xml|swp|sh)$', x)]
    
    def is_processed(self, outdir: str, recursive: bool = False) -> bool:
        """
        check whether a scene has already been processed and stored in the defined output directory
        (and subdirectories if scanned recursively)

        Parameters
        ----------
        outdir
            the directory to be checked
        recursive
            also scan subdirectories for output?

        Returns
        -------
            does an image matching the scene pattern exist?
        """
        if os.path.isdir(outdir):
            # '{}.*tif$'.format(self.outname_base())
            result = finder(target=outdir, matchlist=[self.outname_base()],
                            regex=True, recursive=recursive)
            return len(result) != 0
        else:
            return False
    
    def outname_base(self, extensions: list[str] | None = None) -> str:
        """
        parse a string containing basic information about the scene in standardized format.
        Currently, this id contains the sensor (4 digits), acquisition mode (4 digits), orbit (1 digit)
        and acquisition start time (15 digits)., e.g. `S1A__IW___A_20150523T122350`.
        
        Parameters
        ----------
        extensions
            the names of additional parameters to append to the basename, e.g. ``['orbitNumber_rel']``
        
        Returns
        -------
            a standardized name unique to the scene   
        """
        
        fields = ('{:_<4}'.format(self.sensor),
                  '{:_<4}'.format(self.acquisition_mode),
                  self.orbit,
                  self.start)
        out = '_'.join(fields)
        if isinstance(extensions, list) and len(extensions) is not None:
            ext = '_'.join([str(getattr(self, key)) for key in extensions])
            out += '_' + ext
        return out
    
    @staticmethod
    def parse_date(x: str | datetime) -> str:
        """
        this function gathers known time formats provided in the different SAR products and converts them to a common
        standard of the form YYYYMMDDTHHMMSS.

        Parameters
        ----------
        x
            the time stamp

        Returns
        -------
            the converted time stamp in format YYYYmmddTHHMMSS
        """
        return parse_date(x)
    
    @abc.abstractmethod
    def quicklook(self, outname: str, format: str = 'kmz') -> None:
        """
        export a quick look image of the scene

        Parameters
        ----------
        outname
            the name of the output file
        format
            the format of the file to write;
            currently only kmz is supported

        Examples
        --------

        >>> from pyroSAR import identify
        >>> scene = identify('S1A_IW_GRDH_1SDV_20180101T170648_20180101T170713_019964_021FFD_DA78.zip')
        >>> scene.quicklook('S1A__IW___A_20180101T170648.kmz')
        """
        raise NotImplementedError
    
    @property
    def start_dt(self) -> datetime:
        """
        
        Returns
        -------
            the acquisition start time as timezone-aware datetime object
        """
        out = datetime.strptime(self.start, '%Y%m%dT%H%M%S')
        return out.replace(tzinfo=timezone.utc)
    
    @property
    def stop_dt(self) -> datetime:
        """
        
        Returns
        -------
            the acquisition stop time as timezone-aware datetime object
        """
        out = datetime.strptime(self.stop, '%Y%m%dT%H%M%S')
        return out.replace(tzinfo=timezone.utc)
    
    def summary(self) -> None:
        """
        print the set of standardized scene metadata attributes
        """
        print(self.__str__())
    
    @abc.abstractmethod
    def scanMetadata(self) -> MetaDict:
        """
        scan SAR scenes for metadata attributes.
        The returned dictionary is registered as attribute `meta` by the class upon object initialization.
        This dictionary furthermore needs to return a set of standardized attribute keys,
        which are directly registered as object attributes.

        Returns
        -------
            the derived attributes

        """
        raise NotImplementedError
    
    @abc.abstractmethod
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        """
        Unpack the SAR scene into a defined directory.

        Parameters
        ----------
        directory
            the base directory into which the scene is unpacked
        overwrite
            overwrite an existing unpacked scene?
        exist_ok
            allow existing output files and do not create new ones?
        """
        raise NotImplementedError
    
    def _unpack(
            self,
            directory: str,
            offset: str | None = None,
            overwrite: bool = False,
            exist_ok: bool = False
    ) -> None:
        """
        general function for unpacking scene archives; to be called by implementations of ID.unpack.
        Will reset object attributes `scene` and `file` to point to the locations of the unpacked scene.
        Archives with a member that would be written outside of `directory` are refused.
        
        Parameters
        ----------
        directory
            the name of the directory in which the files are written
        offset
            an archive directory offset; to be defined if only a subdirectory is to be unpacked (see e.g. TSX.unpack)
        overwrite
            should an existing directory be overwritten?
        exist_ok
            do not attempt unpacking if the target directory already exists? Ignored if ``overwrite==True``
        """
        do_unpack = True
        if os.path.isdir(directory):
            if overwrite:
                shutil.rmtree(directory)
            else:
                if exist_ok:
                    do_unpack = False
                else:
                    raise RuntimeError('target scene directory already exists: {}'.format(directory))
        os.makedirs(directory, exist_ok=True)
        
        def refuse(reason: str) -> NoReturn:
            # with exist_ok=True, a later call would mistake an incomplete directory for the unpacked scene
            shutil.rmtree(directory)
            raise RuntimeError(f'refusing to unpack {self.scene}: {reason}')
        
        def tar_filter(member: tf.TarInfo, path: str) -> tf.TarInfo:
            try:
                return tf.data_filter(member, path)
            except tf.FilterError as e:
                refuse(str(e))
        
        if do_unpack:
            if tf.is_tarfile(self.scene):
                # not available in Python 3.11.0 to 3.11.3, unless backported
                if not hasattr(tf, 'data_filter'):
                    refuse('unpacking TAR archives safely requires Python >=3.11.4')
                log.info(f'unpacking scene to {directory}')
                archive = tf.open(self.scene, 'r')
                archive.extraction_filter = tar_filter
                names = archive.getnames()
                if offset is not None:
                    names = [x for x in names if x.startswith(offset)]
                header = os.path.commonprefix(names)
                
                if header in names:
                    if archive.getmember(header).isdir():
                        for item in sorted(names):
                            if item != header:
                                member = archive.getmember(item)
                                if offset is not None:
                                    member.name = member.name.replace(offset + '/', '')
                                archive.extract(member, directory)
                        archive.close()
                    else:
                        archive.extractall(directory)
                        archive.close()
            
            elif zf.is_zipfile(self.scene):
                log.info(f'unpacking scene to {directory}')
                archive = zf.ZipFile(self.scene, 'r')
                names = archive.namelist()
                header = os.path.commonprefix(names)
                if header.endswith('/'):
                    root = os.path.join(os.path.abspath(directory), '')
                    for item in sorted(names):
                        if item != header:
                            repl = item.replace(header, '', 1)
                            outname = os.path.join(directory, repl)
                            outname = outname.replace('/', os.path.sep)
                            if not os.path.join(os.path.abspath(outname), '').startswith(root):
                                refuse(f'{item!r} would be written outside of the scene directory')
                            if item.endswith('/'):
                                os.makedirs(outname, exist_ok=True)
                            else:
                                os.makedirs(os.path.dirname(outname), exist_ok=True)
                                try:
                                    with open(outname, 'wb') as outfile:
                                        outfile.write(archive.read(item))
                                except zf.BadZipfile:
                                    log.info('corrupt archive, unpacking failed')
                                    continue
                    archive.close()
                else:
                    archive.extractall(directory)
                    archive.close()
            else:
                log.info('unpacking is only supported for TAR and ZIP archives')
                return
        
        self.scene = directory
        main = os.path.join(self.scene, os.path.basename(self.file))
        self.file = main if os.path.isfile(main) else self.scene


class BEAM_DIMAP(ID):
    """
    Handler class for BEAM-DIMAP data

    Sensors:
        * SNAP supported sensors
    """
    
    def __init__(self, scene: str) -> None:
        
        if not scene.lower().endswith('.dim'):
            raise RuntimeError('Scene format is not BEAM-DIMAP')
        
        self.root = None
        self.scene = scene
        self.meta = self.scanMetadata()
        
        super(BEAM_DIMAP, self).__init__(self.meta)
    
    def scanMetadata(self) -> MetaDict:
        meta = dict()
        
        self.root = ET.parse(self.scene).getroot()
        
        def get_by_name(attr: list[str] | str, section: str = 'Abstracted_Metadata') -> str:
            msg = 'cannot get attribute "{}" from section "{}"'
            if isinstance(attr, list):
                for i, item in enumerate(attr):
                    try:
                        return get_by_name(item, section=section)
                    except RuntimeError:
                        continue
                raise RuntimeError(msg.format('|'.join(attr), section))
            else:
                element = self.root.find(f'.//MDElem[@name="{section}"]')
                out = element.find(f'.//MDATTR[@name="{attr}"]')
                if out is None or out.text in ['99999', '99999.0']:
                    raise RuntimeError(msg.format(attr, section))
                return out.text
        
        missions = {'ENVISAT': 'ASAR',
                    'ERS1': 'ERS1',
                    'ERS2': 'ERS2',
                    'SENTINEL-1A': 'S1A',
                    'SENTINEL-1B': 'S1B',
                    'SENTINEL-1C': 'S1C',
                    'SENTINEL-1D': 'S1D'}
        
        section = 'Abstracted_Metadata'
        meta['sensor'] = missions[get_by_name('MISSION', section=section)]
        if re.search('S1[A-Z]', meta['sensor']):
            meta['acquisition_mode'] = get_by_name('ACQUISITION_MODE', section=section)
            meta['product'] = self.root.find('.//PRODUCT_TYPE').text
        elif meta['sensor'] in ['ASAR', 'ERS1', 'ERS2']:
            product_type = get_by_name('PRODUCT_TYPE', section=section)
            meta['acquisition_mode'] = product_type[4:7]
            # product overview table: https://doi.org/10.5167/UZH-96146
            if meta['acquisition_mode'] in ['APS', 'IMS', 'WSS']:
                meta['product'] = 'SLC'
            elif meta['acquisition_mode'] in ['APP', 'IMP']:
                meta['product'] = 'PRI'
            elif meta['acquisition_mode'] in ['APM', 'IMM', 'WSM']:
                meta['product'] = 'MR'
            else:
                raise RuntimeError(f"unsupported acquisition mode: '{meta['acquisition_mode']}'")
        else:
            raise RuntimeError('unknown sensor {}'.format(meta['sensor']))
        
        meta['IPF_version'] = get_by_name('Processing_system_identifier', section=section)
        
        meta['orbit'] = get_by_name('PASS', section=section)[0]
        pols = [x.text for x in self.root.findall('.//MDATTR[@desc="Polarization"]')]
        pols = list(filter(None, pols))
        meta['polarizations'] = list(set([x for x in pols if '-' not in x]))
        meta['spacing'] = (round(float(get_by_name('range_spacing', section=section)), 6),
                           round(float(get_by_name('azimuth_spacing', section=section)), 6))
        meta['looks'] = (float(get_by_name('range_looks', section=section)),
                         float(get_by_name('azimuth_looks', section=section)))
        meta['samples'] = int(self.root.find('.//BAND_RASTER_WIDTH').text)
        meta['lines'] = int(self.root.find('.//BAND_RASTER_HEIGHT').text)
        meta['bands'] = int(self.root.find('.//NBANDS').text)
        meta['orbitNumber_abs'] = int(get_by_name('ABS_ORBIT', section=section))
        meta['orbitNumber_rel'] = int(get_by_name('REL_ORBIT', section=section))
        meta['cycleNumber'] = int(get_by_name(['orbit_cycle', 'CYCLE'], section=section))
        meta['frameNumber'] = int(get_by_name(['data_take_id', 'ABS_ORBIT'], section=section))
        
        meta['swath'] = get_by_name('SWATH', section=section)
        
        srgr = bool(int(get_by_name('srgr_flag', section=section)))
        meta['image_geometry'] = 'GROUND_RANGE' if srgr else 'SLANT_RANGE'
        #################################################################################
        # start, stop
        start = datetime.strptime(self.root.find('.//PRODUCT_SCENE_RASTER_START_TIME').text,
                                  '%d-%b-%Y %H:%M:%S.%f')
        meta['start'] = start.strftime('%Y%m%dT%H%M%S')
        stop = datetime.strptime(self.root.find('.//PRODUCT_SCENE_RASTER_STOP_TIME').text,
                                 '%d-%b-%Y %H:%M:%S.%f')
        meta['stop'] = stop.strftime('%Y%m%dT%H%M%S')
        #################################################################################
        # incident angle
        # the incident angle is not stored consistently so several options are tried
        while True:
            # may be missing or set to '99999.0'
            try:
                inc_near = get_by_name('incidence_near', section=section)
                inc_far = get_by_name('incidence_far', section=section)
                incidence = (float(inc_near) + float(inc_far)) / 2
                break
            except RuntimeError:
                pass
            # this attribute might only apply to Sentinel-1
            inc_elements = self.root.findall('.//MDATTR[@name="incidenceAngleMidSwath"]')
            if len(inc_elements) > 0:
                incidence = [float(x.text) for x in inc_elements]
                incidence = mean(incidence)
                break
            # the tie point grids are no longer present in geocoded products
            inc_grid = os.path.join(self.scene.replace('.dim', '.data'),
                                    'tie_point_grids', 'incident_angle.img')
            if os.path.isfile(inc_grid):
                ras = gdal.Open(inc_grid)
                arr = ras.ReadAsArray()
                incidence = np.mean(arr[arr != 0])
                ras = arr = None
                break
            raise ValueError('cannot read the incident angle')
        meta['incidence'] = incidence
        #################################################################################
        # projection
        if self.root.find('.//WKT') is not None:
            meta['projection'] = self.root.find('.//WKT').text.lstrip()
        else:
            meta['projection'] = crsConvert(4326, 'wkt')
        #################################################################################
        # coordinates
        keys = ['{}_{}_{}'.format(a, b, c)
                for a in ['first', 'last']
                for b in ['far', 'near']
                for c in ['lat', 'long']]
        coords = {key: float(get_by_name(key, section=section))
                  for key in keys}
        
        meta['coordinates'] = [(coords['first_near_long'], coords['first_near_lat']),
                               (coords['last_near_long'], coords['last_near_lat']),
                               (coords['last_far_long'], coords['last_far_lat']),
                               (coords['first_far_long'], coords['first_far_lat'])]
        #################################################################################
        return meta
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        raise RuntimeError('unpacking of BEAM-DIMAP products is not supported')


class CEOS_ERS(ID):
    """
    Handler class for ERS data in CEOS format
    
    Sensors:
        * ERS1
        * ERS2
    
    Reference:
        ER-IS-EPO-GS-5902-3: Annex C. ERS SAR.SLC/SLC-I. CCT and EXABYTE
        (`ESA 1998 <https://earth.esa.int/documents/10174/1597298/SAR05E.pdf>`_)
    """
    
    def __init__(self, scene: str) -> None:
        self.pattern = patterns.ceos_ers
        
        self.pattern_pid = r'(?P<sat_id>(?:SAR|ASA))_' \
                           r'(?P<image_mode>(?:IM(?:S|P|G|M|_)|AP(?:S|P|G|M|_)|WV(?:I|S|W|_)|WS(?:M|S|_)))_' \
                           r'(?P<processing_level>[012B][CP])'
        
        self.scene = os.path.realpath(scene)
        
        self.examine()
        
        self.meta = self.scanMetadata()
        
        # register the standardized meta attributes as object attributes
        super(CEOS_ERS, self).__init__(self.meta)
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        if self.sensor in ['ERS1', 'ERS2']:
            base_file = re.sub(r'\.PS$', '', os.path.basename(self.file))
            base_dir = os.path.basename(directory.strip('/'))
            
            outdir = directory if base_file == base_dir else os.path.join(directory, base_file)
            
            self._unpack(outdir, overwrite=overwrite, exist_ok=exist_ok)
        else:
            raise NotImplementedError('sensor {} not implemented yet'.format(self.sensor))
    
    def scanMetadata(self) -> MetaDict:
        meta = dict()
        
        match = re.match(re.compile(self.pattern), os.path.basename(self.file))
        match2 = re.match(re.compile(self.pattern_pid), match.group('product_id'))
        
        if re.search('IM__0', match.group('product_id')):
            raise RuntimeError('product level 0 not supported (yet)')
        
        meta['acquisition_mode'] = match2.group('image_mode')
        meta['product'] = 'SLC' if meta['acquisition_mode'] in ['IMS', 'APS', 'WSS'] else 'PRI'
        
        lea_obj = self.getFileObj(self.findfiles('LEA_01.001')[0])
        lea = lea_obj.read()
        lea_obj.close()
        fdr = lea[0:720]  # file descriptor record
        dss = lea[720:(720 + 1886)]  # data set summary record
        mpd = lea[(720 + 1886):(720 + 1886 + 1620)]  # map projection data record
        ppd_start = 720 + 1886 + 1620
        ppd_length = struct.unpack('>i', lea[ppd_start + 8: ppd_start + 12])[0]
        ppd = lea[ppd_start:ppd_length]  # platform position data record
        frd_start = 720 + 1886 + 1620 + ppd_length
        frd = lea[frd_start:(frd_start + 12288)]  # facility related data record
        
        meta['sensor'] = dss[396:412].strip().decode()
        meta['start'] = self.parse_date(str(dss[1814:1838].decode('utf-8')))
        meta['stop'] = self.parse_date(str(dss[1862:1886].decode('utf-8')))
        meta['polarizations'] = ['VV']
        looks_range = float(dss[1174:1190])
        looks_azimuth = float(dss[1190:1206])
        meta['looks'] = (looks_range, looks_azimuth)
        meta['heading'] = float(dss[468:476])
        meta['orbit'] = 'D' if meta['heading'] > 180 else 'A'
        orbitNumber, frameNumber = map(int, re.findall('[0-9]+', dss[36:68].decode('utf-8')))
        meta['orbitNumber_abs'] = orbitNumber
        meta['frameNumber'] = frameNumber
        orbitInfo = passdb_query(meta['sensor'], datetime.strptime(meta['start'], '%Y%m%dT%H%M%S'))
        meta['cycleNumber'] = orbitInfo['cycleNumber']
        meta['orbitNumber_rel'] = orbitInfo['orbitNumber_rel']
        spacing_azimuth = float(dss[1686:1702])
        spacing_range = float(dss[1702:1718])
        meta['spacing'] = (spacing_range, spacing_azimuth)
        meta['incidence_angle'] = float(dss[484:492])
        meta['proc_facility'] = dss[1045:1061].strip().decode()
        meta['proc_system'] = dss[1061:1069].strip().decode()
        meta['proc_version'] = dss[1069:1077].strip().decode()
        
        meta['antenna_flag'] = int(frd[658:662])
        meta['k_db'] = -10 * math.log(float(frd[662:678]), 10)
        meta['sc_db'] = {'ERS1': 59.61, 'ERS2': 60}[meta['sensor']]
        
        meta['samples'] = int(mpd[60:76])
        meta['lines'] = int(mpd[76:92])
        ul = (float(mpd[1088:1104]), float(mpd[1072:1088]))
        ur = (float(mpd[1120:1136]), float(mpd[1104:1120]))
        lr = (float(mpd[1152:1168]), float(mpd[1136:1152]))
        ll = (float(mpd[1184:1200]), float(mpd[1168:1184]))
        meta['coordinates'] = [ul, ur, lr, ll]
        meta['projection'] = crsConvert(4326, 'wkt')
        return meta
        
        # def correctAntennaPattern(self):
        # the following section is only relevant for PRI products and can be considered future work
        # select antenna gain correction lookup file from extracted meta information
        # the lookup files are stored in a subfolder CAL which is included in the pythonland software package
        # if sensor == 'ERS1':
        #     if date < 19950717:
        #         antenna = 'antenna_ERS1_x_x_19950716'
        #     else:
        #         if proc_sys == 'VMP':
        #             antenna = 'antenna_ERS2_VMP_v68_x' if proc_vrs >= 6.8 else 'antenna_ERS2_VMP_x_v67'
        #         elif proc_fac == 'UKPAF' and date < 19970121:
        #             antenna = 'antenna_ERS1_UKPAF_19950717_19970120'
        #         else:
        #             antenna = 'antenna_ERS1'
        # else:
        #     if proc_sys == 'VMP':
        #         antenna = 'antenna_ERS2_VMP_v68_x' if proc_vrs >= 6.8 else 'antenna_ERS2_VMP_x_v67'
        #     elif proc_fac == 'UKPAF' and date < 19970121:
        #         antenna = 'antenna_ERS2_UKPAF_x_19970120'
        #     else:
        #         antenna = 'antenna_ERS2'


class CEOS_PSR(ID):
    """
    Handler class for ALOS-PALSAR data in CEOS format
    
    Sensors:
        * PSR1
        * PSR2

    PALSAR-1:
        References:
            * NEB-01006: ALOS/PALSAR Level 1 Product Format Description
              (`JAXA 2006 <https://www.eorc.jaxa.jp/ALOS/en/doc/fdata/PALSAR_L10_J_ENa.zip>`_)
            * NEB-070062B: ALOS/PALSAR Level 1.1/1.5 Product Format Description
              (`JAXA 2009 <https://www.eorc.jaxa.jp/ALOS/en/doc/fdata/PALSAR_x_Format_EL.pdf>`_)
        Products / processing levels:
            * 1.0
            * 1.1
            * 1.5
        Acquisition modes:
            * AB: [SP][HWDPC]
            * A: supplemental remarks of the sensor type:
                * S: Wide observation mode
                * P: all other modes
            * B: observation mode
                * H: Fine mode
                * W: ScanSAR mode
                * D: Direct downlink mode
                * P: Polarimetry mode
                * C: Calibration mode
    
    PALSAR-2:
        Reference:
            ALOS-2/PALSAR-2 Level 1.1/1.5/2.1/3.1 CEOS SAR Product Format Description
            (`JAXA 2014 <https://www.eorc.jaxa.jp/ALOS-2/en/doc/fdata/PALSAR-2_xx_Format_CEOS_E_r.pdf>`_).
        Products / processing levels:
            * 1.0
            * 1.1
            * 1.5
        Acquisition modes:
            * SBS: Spotlight mode
            * UBS: Ultra-fine mode Single polarization
            * UBD: Ultra-fine mode Dual polarization
            * HBS: High-sensitive mode Single polarization
            * HBD: High-sensitive mode Dual polarization
            * HBQ: High-sensitive mode Full (Quad.) polarimetry
            * FBS: Fine mode Single polarization
            * FBD: Fine mode Dual polarization
            * FBQ: Fine mode Full (Quad.) polarimetry
            * WBS: Scan SAR nominal [14MHz] mode Single polarization
            * WBD: Scan SAR nominal [14MHz] mode Dual polarization
            * WWS: Scan SAR nominal [28MHz] mode Single polarization
            * WWD: Scan SAR nominal [28MHz] mode Dual polarization
            * VBS: Scan SAR wide mode Single polarization
            * VBD: Scan SAR wide mode Dual polarization
    """
    
    def __init__(self, scene: str) -> None:
        
        self.scene = os.path.realpath(scene)
        
        candidates = [patterns.ceos_psr1, patterns.ceos_psr2]
        
        for i, pattern in enumerate(candidates):
            self.pattern = pattern
            try:
                self.examine()
                break
            except RuntimeError as e:
                if i + 1 == len(candidates):
                    raise e
        
        self.meta = self.scanMetadata()
        
        # register the standardized meta attributes as object attributes
        super(CEOS_PSR, self).__init__(self.meta)
    
    def _getLeaderfileContent(self) -> bytes:
        led_obj = self.getFileObj(self.led_filename)
        led = led_obj.read()
        led_obj.close()
        return led
    
    def _img_get_coordinates(self) -> Coordinates:
        img_filename = self.findfiles('IMG')[0]
        img_obj = self.getFileObj(img_filename)
        imageFileDescriptor = img_obj.read(720)
        
        lineRecordLength = int(imageFileDescriptor[186:192])  # bytes per line + 412
        numberOfRecords = int(imageFileDescriptor[180:186])
        
        signalDataDescriptor1 = img_obj.read(412)
        img_obj.seek(720 + lineRecordLength * (numberOfRecords - 1))
        signalDataDescriptor2 = img_obj.read()
        
        img_obj.close()
        
        lat = [signalDataDescriptor1[192:196], signalDataDescriptor1[200:204],
               signalDataDescriptor2[192:196], signalDataDescriptor2[200:204]]
        
        lon = [signalDataDescriptor1[204:208], signalDataDescriptor1[212:216],
               signalDataDescriptor2[204:208], signalDataDescriptor2[212:216]]
        
        lat = [struct.unpack('>i', x)[0] / 1000000. for x in lat]
        lon = [struct.unpack('>i', x)[0] / 1000000. for x in lon]
        
        return list(zip(lon, lat))
    
    def _parseSummary(self) -> MetaDict:
        try:
            summary_file = self.getFileObj(self.findfiles('summary|workreport')[0])
        except IndexError:
            return {}
        text = summary_file.getvalue().decode('utf-8').strip()
        summary_file.close()
        summary = ast.literal_eval('{"' + re.sub(r'\s*=', '":', text).replace('\n', ',"') + '}')
        for x, y in summary.items():
            summary[x] = parse_literal(y)
        return summary
    
    @property
    def led_filename(self) -> str:
        return self.findfiles(self.pattern)[0]
    
    def scanMetadata(self) -> MetaDict:
        ################################################################################################################
        # read leader (LED) file
        led = self._getLeaderfileContent()
        
        # read summary text file
        meta = self._parseSummary()
        
        # read polarizations from image file names
        meta['polarizations'] = [re.search('[HV]{2}', os.path.basename(x)).group(0) for x in self.findfiles('^IMG-')]
        ################################################################################################################
        # read start and stop time
        
        try:
            meta['start'] = self.parse_date(meta['Img_SceneStartDateTime'])
            meta['stop'] = self.parse_date(meta['Img_SceneEndDateTime'])
        except (AttributeError, KeyError):
            try:
                start_string = re.search('Img_SceneStartDateTime[ ="0-9:.]*', led).group()
                stop_string = re.search('Img_SceneEndDateTime[ ="0-9:.]*', led).group()
                meta['start'] = self.parse_date(re.search(r'\d+\s[\d:.]+', start_string).group())
                meta['stop'] = self.parse_date(re.search(r'\d+\s[\d:.]+', stop_string).group())
            except AttributeError:
                raise IndexError('start and stop time stamps cannot be extracted; see file {}'
                                 .format(self.led_filename))
        ################################################################################################################
        # read file descriptor record
        p0 = 0
        p1 = struct.unpack('>i', led[8:12])[0]
        fileDescriptor = led[p0:p1]
        # dataSetSummary
        dss_n = int(fileDescriptor[180:186])
        dss_l = int(fileDescriptor[186:192])
        # mapProjectionData
        mpd_n = int(fileDescriptor[192:198])
        mpd_l = int(fileDescriptor[198:204])
        # platformPositionData
        ppd_n = int(fileDescriptor[204:210])
        ppd_l = int(fileDescriptor[210:216])
        # attitudeData
        adr_n = int(fileDescriptor[216:222])
        adr_l = int(fileDescriptor[222:228])
        # radiometricData
        rdr_n = int(fileDescriptor[228:234])
        rdr_l = int(fileDescriptor[234:240])
        # dataQualitySummary
        dqs_n = int(fileDescriptor[252:258])
        dqs_l = int(fileDescriptor[258:264])
        meta['sensor'] = {'AL1': 'PSR1', 'AL2': 'PSR2'}[fileDescriptor[48:51].decode('utf-8')]
        ################################################################################################################
        # read leader file name information
        
        match = re.match(re.compile(self.pattern), os.path.basename(self.led_filename))
        
        if meta['sensor'] == 'PSR1':
            meta['acquisition_mode'] = match.group('sub') + match.group('mode')
        else:
            meta['acquisition_mode'] = match.group('mode')
        meta['product'] = match.group('level')
        ################################################################################################################
        # read led records
        p0 = p1
        p1 += dss_l * dss_n
        dataSetSummary = led[p0:p1]
        
        if mpd_n > 0:
            p0 = p1
            p1 += mpd_l * mpd_n
            mapProjectionData = led[p0:p1]
        else:
            mapProjectionData = None
        
        p0 = p1
        p1 += ppd_l * ppd_n
        platformPositionData = led[p0:p1]
        
        p0 = p1
        p1 += adr_l * adr_n
        attitudeData = led[p0:p1]
        
        p0 = p1
        p1 += rdr_l * rdr_n
        radiometricData = led[p0:p1]
        
        p0 = p1
        p1 += dqs_l * dqs_n
        dataQualitySummary = led[p0:p1]
        
        facilityRelatedData = []
        while p1 < len(led):
            p0 = p1
            length = struct.unpack('>i', led[(p0 + 8):(p0 + 12)])[0]
            p1 += length
            facilityRelatedData.append(led[p0:p1])
        ################################################################################################################
        # read map projection data record
        
        if mapProjectionData is not None:
            lat = list(map(float, [mapProjectionData[1072:1088],
                                   mapProjectionData[1104:1120],
                                   mapProjectionData[1136:1152],
                                   mapProjectionData[1168:1184]]))
            lon = list(map(float, [mapProjectionData[1088:1104],
                                   mapProjectionData[1120:1136],
                                   mapProjectionData[1152:1168],
                                   mapProjectionData[1184:1200]]))
            meta['coordinates'] = list(zip(lon, lat))
            
            # https://github.com/datalyze-solutions/LandsatProcessingPlugin/blob/master/src/metageta/formats/alos.py
            
            src_srs = osr.SpatialReference()
            # src_srs.SetGeogCS('GRS 1980','GRS 1980','GRS 1980',6378137.00000,298.2572220972)
            src_srs.SetWellKnownGeogCS('WGS84')
            # Proj CS
            projdesc = mapProjectionData[412:444].strip()
            epsg = 0  # default
            if projdesc == 'UTM-PROJECTION':
                nZone = int(mapProjectionData[476:480])
                dfFalseNorthing = float(mapProjectionData[496:512])
                if dfFalseNorthing > 0.0:
                    bNorth = False
                    epsg = 32700 + nZone
                else:
                    bNorth = True
                    epsg = 32600 + nZone
                src_srs.ImportFromEPSG(epsg)
                # src_srs.SetUTM(nZone,bNorth) #generates WKT that osr.SpatialReference.AutoIdentifyEPSG() doesn't return an EPSG for
            elif projdesc == 'UPS-PROJECTION':
                dfCenterLon = float(mapProjectionData[624, 640])
                dfCenterLat = float(mapProjectionData[640, 656])
                dfScale = float(mapProjectionData[656, 672])
                src_srs.SetPS(dfCenterLat, dfCenterLon, dfScale, 0.0, 0.0)
            elif projdesc == 'MER-PROJECTION':
                dfCenterLon = float(mapProjectionData[736, 752])
                dfCenterLat = float(mapProjectionData[752, 768])
                src_srs.SetMercator(dfCenterLat, dfCenterLon, 0, 0, 0)
            elif projdesc == 'LCC-PROJECTION':
                dfCenterLon = float(mapProjectionData[736, 752])
                dfCenterLat = float(mapProjectionData[752, 768])
                dfStdP1 = float(mapProjectionData[768, 784])
                dfStdP2 = float(mapProjectionData[784, 800])
                src_srs.SetLCC(dfStdP1, dfStdP2, dfCenterLat, dfCenterLon, 0, 0)
            meta['projection'] = src_srs.ExportToWkt()
        
        else:
            coordinates = self._img_get_coordinates()
            if all([x == (0, 0) for x in coordinates]):
                meta['projection'] = None
            else:
                meta['coordinates'] = coordinates
                meta['projection'] = crsConvert(4326, 'wkt')
        ################################################################################################################
        # read data set summary record
        
        if meta['product'] == '1.5':
            meta["heading_scene"] = float(dataSetSummary[148:164])
            meta["heading"] = float(dataSetSummary[468:476])
        else:
            meta["heading_scene"] = None
            meta["heading"] = None
        
        scene_id = dataSetSummary[20:52].decode('ascii')
        
        if meta['sensor'] == 'PSR1':
            pattern = r'(?P<sat_id>[A-Z]{2})' \
                      r'(?P<sensor_id>[A-Z]{3})' \
                      r'(?P<sensor_id_sub>[A-Z]{1})' \
                      r'(?P<orbitNumber>[0-9]{5})' \
                      r'(?P<frameNumber>[0-9]{4})'
        elif meta['sensor'] == 'PSR2':
            pattern = r'(?P<sat_id>[A-Z0-9]{5})' \
                      r'(?P<orbitNumber>[0-9]{5})' \
                      r'(?P<frameNumber>[0-9]{4})-' \
                      r'(?P<obs_day>[0-9]{6})[ ]{11}'
        else:
            raise ValueError('sensor must be either PSR1 or PSR2; is: {}'.format(meta['sensor']))
        
        match = re.match(re.compile(pattern), scene_id)
        
        orbitsPerCycle = {'PSR1': 671, 'PSR2': 207}[meta['sensor']]
        
        meta['orbitNumber_abs'] = int(match.group('orbitNumber'))
        meta['orbitNumber_rel'] = meta['orbitNumber_abs'] % orbitsPerCycle
        meta['cycleNumber'] = meta['orbitNumber_abs'] // orbitsPerCycle + 1
        meta['frameNumber'] = int(match.group('frameNumber'))
        
        try:
            meta['lines'] = int(dataSetSummary[324:332]) * 2
        except ValueError:
            if 'Pdi_NoOfLines' in meta.keys():
                meta['lines'] = meta['Pdi_NoOfLines']
            else:
                meta['lines'] = None
        try:
            meta['samples'] = int(dataSetSummary[332:340]) * 2
        except ValueError:
            if 'Pdi_NoOfPixels' in meta.keys():
                meta['samples'] = meta['Pdi_NoOfPixels']
            else:
                meta['samples'] = None
        meta['incidence'] = float(dataSetSummary[484:492])
        meta['wavelength'] = float(dataSetSummary[500:516]) * 100  # in cm
        meta['proc_facility'] = dataSetSummary[1046:1062].strip()
        meta['proc_system'] = dataSetSummary[1062:1070].strip()
        meta['proc_version'] = dataSetSummary[1070:1078].strip()
        
        try:
            azlks = float(dataSetSummary[1174:1190])
            rlks = float(dataSetSummary[1190:1206])
            meta['looks'] = (rlks, azlks)
        except ValueError:
            meta['looks'] = (None, None)
        
        meta['orbit'] = dataSetSummary[1534:1542].decode('utf-8').strip()[0]
        
        try:
            spacing_azimuth = float(dataSetSummary[1686:1702])
            spacing_range = float(dataSetSummary[1702:1718])
            meta['spacing'] = (spacing_range, spacing_azimuth)
        except ValueError:
            meta['spacing'] = (None, None)
        ################################################################################################################
        # read radiometric data record
        if len(radiometricData) > 0:
            meta['k_dB'] = float(radiometricData[20:36])
        else:
            meta['k_dB'] = None
        ################################################################################################################
        # additional notes
        
        # the following can be used to read platform position time from the led file
        # this covers a larger time frame than the actual scene sensing time
        # y, m, d, nd, s = platformPositionData[144:182].split()
        # start = datetime(int(y), int(m), int(d)) + timedelta(seconds=float(s))
        # npoints = int(platformPositionData[140:144])
        # interval = float(platformPositionData[182:204])
        # stop = start + timedelta(seconds=(npoints - 1) * interval)
        # parse_date(start)
        # parse_date(stop)
        
        return meta
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        outdir = os.path.join(directory, os.path.basename(self.file).replace('LED-', ''))
        self._unpack(outdir, overwrite=overwrite, exist_ok=exist_ok)


class EORC_PSR(ID):
    """
    Handler class for ALOS-2/PALSAR-2 data in EORC (Earth Observation Research Center) Path format
    
    Sensors:
        * PALSAR-2

    PALSAR-2:
        Reference: 
            NDX-150019: ALOS-2/PALSAR-2 EORC Path Product Format Description (JAXA 2016)
        Products / processing levels:
            * 1.5
        Acquisition modes:
            * FBD: Fine mode Dual polarization
            * WBD: Scan SAR nominal [14MHz] mode Dual polarization
    """
    
    def __init__(self, scene: str) -> None:
        
        self.scene = os.path.realpath(scene)
        
        self.pattern = patterns.eorc_psr
        
        self.examine()
        
        self.meta = self.scanMetadata()
        
        # register the standardized meta attributes as object attributes
        super(EORC_PSR, self).__init__(self.meta)
    
    def _getHeaderfileContent(self) -> list[str]:
        head_obj = self.getFileObj(self.header_filename)
        head = head_obj.read().decode('utf-8')
        head = list(head.split('\n'))
        head_obj.close()
        return head
    
    def _img_get_coordinates(self) -> Coordinates:
        img_filename = self.findfiles('IMG')[0]
        img_obj = self.getFileObj(img_filename)
        imageFileDescriptor = img_obj.read(720)
        
        lineRecordLength = int(imageFileDescriptor[186:192])  # bytes per line + 412
        numberOfRecords = int(imageFileDescriptor[180:186])
        
        signalDataDescriptor1 = img_obj.read(412)
        img_obj.seek(720 + lineRecordLength * (numberOfRecords - 1))
        signalDataDescriptor2 = img_obj.read()
        
        img_obj.close()
        
        lat = [signalDataDescriptor1[192:196], signalDataDescriptor1[200:204],
               signalDataDescriptor2[192:196], signalDataDescriptor2[200:204]]
        
        lon = [signalDataDescriptor1[204:208], signalDataDescriptor1[212:216],
               signalDataDescriptor2[204:208], signalDataDescriptor2[212:216]]
        
        lat = [struct.unpack('>i', x)[0] / 1000000. for x in lat]
        lon = [struct.unpack('>i', x)[0] / 1000000. for x in lon]
        
        return list(zip(lon, lat))
    
    def _parseFacter_m(self) -> list[str]:
        try:
            facter_file = self.findfiles('facter_m.dat')[0]
        except IndexError:
            return []
        facter_obj = self.getFileObj(facter_file)
        facter_m = facter_obj.read().decode('utf-8')
        facter_m = list(facter_m.split('\n'))
        facter_obj.close()
        return facter_m
    
    @property
    def header_filename(self) -> str:
        return self.findfiles(self.pattern)[0]
    
    def scanMetadata(self) -> MetaDict:
        ################################################################################################################
        # read header (HDR) file
        header = self._getHeaderfileContent()
        header = [head.replace(" ", "") for head in header]
        
        # read summary text file
        facter_m = self._parseFacter_m()
        facter_m = [fact.replace(" ", "") for fact in facter_m]
        
        meta = {}
        
        # read polarizations from image file names
        meta['polarizations'] = [re.search('[HV]{2}', os.path.basename(x)).group(0) for x in self.findfiles('^sar.')]
        meta['product'] = header[3]
        ################################################################################################################
        # read start and stop time --> TODO: in what format is the start and stop time?
        
        try:
            start_time = facter_m[168].split('.')[0].zfill(2) + facter_m[168].split('.')[1][:4]
            stop_time = facter_m[170].split('.')[0].zfill(2) + facter_m[170].split('.')[1][:4]
        except (AttributeError):
            raise IndexError('start and stop time stamps cannot be extracted; see file facter_m.dat')
        
        meta['start'] = str(header[6])  # +'T'+start_time
        meta['stop'] = str(header[6])  # +'T'+stop_time
        ################################################################################################################
        # read file metadata
        meta['sensor'] = header[2]
        ################################################################################################################
        # read leader file name information
        meta['acquisition_mode'] = header[12]
        # ##############################################################################################################
        # read map projection data 
        
        lat = list(map(float, [header[33], header[35], header[37], header[39]]))
        lon = list(map(float, [header[34], header[36], header[38], header[40]]))
        
        if len(lat) == 0 or len(lon) == 0:
            meta['coordinates'] = self._img_get_coordinates()
        else:
            meta['coordinates'] = list(zip(lon, lat))
        
        meta['projection'] = crsConvert(4918, 'wkt')  # EPSG: 4918: ITRF97, GRS80
        ################################################################################################################
        # read data set summary record
        
        orbitsPerCycle = int(207)
        
        meta['orbitNumber_rel'] = int(header[7])
        meta['cycleNumber'] = header[5]
        meta['frameNumber'] = ''
        meta['orbitNumber_abs'] = int(orbitsPerCycle * (meta['cycleNumber'] - 1) + meta['orbitNumber_rel'])
        
        meta['lines'] = int(float(facter_m[51]))
        meta['samples'] = int(float(facter_m[50]))
        meta['incidence'] = float(facter_m[119])
        meta['proc_facility'] = header[73]
        
        meta['spacing'] = (float(header[51]), float(header[52]))
        
        meta['orbit'] = header[9]
        ################################################################################################################
        # read radiometric data record
        
        meta['k_dB'] = float(header[64])
        
        return meta
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        outdir = os.path.join(directory, os.path.basename(self.file).replace('LED-', ''))
        self._unpack(outdir, overwrite=overwrite, exist_ok=exist_ok)


class ESA(ID):
    """
    Handler class for SAR data in ESA format (Envisat ASAR, ERS-1/2)
    
    Sensors:
        * ASAR
        * ERS1
        * ERS2
    """
    
    def __init__(self, scene: str) -> None:
        
        self.pattern = patterns.esa
        self.pattern_pid = r'(?P<sat_id>(?:SAR|ASA))_' \
                           r'(?P<image_mode>(?:IM(?:S|P|G|M|_)|AP(?:S|P|G|M|_)|WV(?:I|S|W|_)|WS(?:M|S|_)))_' \
                           r'(?P<processing_level>[012B][CP])'
        
        self.scene = os.path.realpath(scene)
        
        if re.search('.[EN][12]$', self.scene):
            self.file = self.scene
        else:
            self.examine()
        
        self.meta = self.scanMetadata()
        
        # register the standardized meta attributes as object attributes
        super(ESA, self).__init__(self.meta)
    
    def scanMetadata(self) -> MetaDict:
        match = re.match(re.compile(self.pattern), os.path.basename(self.file))
        match2 = re.match(re.compile(self.pattern_pid), match.group('product_id'))
        
        if re.search('IM__0', match.group('product_id')):
            raise RuntimeError('product level 0 not supported (yet)')
        
        meta = dict()
        sensor_lookup = {'N1': 'ASAR', 'E1': 'ERS1', 'E2': 'ERS2'}
        meta['sensor'] = sensor_lookup[match.group('satellite_ID')]
        meta['acquisition_mode'] = match2.group('image_mode')
        
        meta['image_geometry'] = 'GROUND_RANGE'
        # product overview table: https://doi.org/10.5167/UZH-96146
        if meta['acquisition_mode'] in ['APS', 'IMS', 'WSS']:
            meta['product'] = 'SLC'
            meta['image_geometry'] = 'SLANT_RANGE'
        elif meta['acquisition_mode'] in ['APP', 'IMP']:
            meta['product'] = 'PRI'
        elif meta['acquisition_mode'] in ['APM', 'IMM', 'WSM']:
            meta['product'] = 'MR'
        else:
            raise RuntimeError(f"unsupported acquisition mode: '{meta['acquisition_mode']}'")
        
        def val_convert(val: str) -> int | float | datetime | str:
            try:
                out = int(val)
            except ValueError:
                try:
                    out = float(val)
                except ValueError:
                    if re.search('[0-9]{2}-[A-Z]{3}-[0-9]{2}', val):
                        out = dateparse(val)
                        out = out.replace(tzinfo=timezone.utc)
                    else:
                        out = val
            return out
        
        def decode(raw: str) -> dict[str, Any]:
            pattern = r'(?P<key>[A-Z0-9_]+)\=(")?(?P<value>.*?)("|<|$)'
            out = {}
            coord_keys = [f'{x}_{y}_{z}'
                          for x in ['FIRST', 'LAST']
                          for y in ['NEAR', 'MID', 'FAR']
                          for z in ['LAT', 'LONG']]
            lines = raw.split('\n')
            for line in lines:
                match = re.match(pattern, line)
                if match:
                    matchdict = match.groupdict()
                    val = val_convert(str(matchdict['value']).strip())
                    if matchdict['key'] in coord_keys:
                        val *= 10 ** -6
                    out[matchdict['key']] = val
            return out
        
        with self.getFileObj(self.file) as obj:
            origin = {}
            mph = obj.read(1247).decode('ascii')
            origin['MPH'] = decode(mph)
            
            sph_size = origin['MPH']['SPH_SIZE']
            dsd_size = origin['MPH']['DSD_SIZE']
            dsd_num = origin['MPH']['NUM_DSD']
            sph_descr_size = sph_size - dsd_size * dsd_num
            
            sph = obj.read(sph_descr_size).decode('ascii')
            origin['SPH'] = decode(sph)
            
            datasets = {}
            for i in range(dsd_num):
                dsd = obj.read(dsd_size).decode('ascii')
                dataset = decode(dsd)
                datasets[dataset.pop('DS_NAME')] = dataset
            origin['DSD'] = datasets
            
            meta['origin'] = origin
            
            key = 'GEOLOCATION GRID ADS'
            ds_offset = origin['DSD'][key]['DS_OFFSET']
            ds_size = origin['DSD'][key]['DS_SIZE']
            dsr_size = origin['DSD'][key]['DSR_SIZE']
            obj.seek(ds_offset)
            geo = obj.read(ds_size)
        
        geo = [geo[i:i + dsr_size] for i in range(0, len(geo), dsr_size)]
        
        keys = ['first_zero_doppler_time', 'attach_flag', 'line_num',
                'num_lines', 'sub_sat_track', 'first_line_tie_points',
                'spare', 'last_zero_doppler_time', 'last_line_tie_points',
                'swath_number']
        lengths = [12, 1, 4, 4, 4, 220, 22, 12, 220, 3, 19]
        
        meta['origin']['GEOLOCATION_GRID_ADS'] = []
        for granule in geo:
            start = 0
            values = {}
            for i, key in enumerate(keys):
                value = granule[start:sum(lengths[:i + 1])]
                if key in ['first_zero_doppler_time', 'last_zero_doppler_time']:
                    unpack = dict(zip(('days', 'seconds', 'microseconds'),
                                      struct.unpack('>lLL', value)))
                    value = datetime(year=2000, month=1, day=1, tzinfo=timezone.utc)
                    value += timedelta(**unpack)
                elif key in ['attach_flag']:
                    value = struct.unpack('B', value)[0]
                elif key in ['line_num', 'num_lines']:
                    value = struct.unpack('>L', value)[0]
                elif key in ['sub_sat_track']:
                    value = struct.unpack('>f', value)[0]
                elif key in ['first_line_tie_points', 'last_line_tie_points']:
                    sample_numbers = struct.unpack('>' + 'L' * 11, value[0:44])
                    slant_range_times = struct.unpack('>' + 'f' * 11, value[44:88])
                    incident_angles = struct.unpack('>' + 'f' * 11, value[88:132])
                    latitudes = struct.unpack('>' + 'l' * 11, value[132:176])
                    latitudes = [x / 1000000. for x in latitudes]
                    longitudes = struct.unpack('>' + 'l' * 11, value[176:220])
                    longitudes = [x / 1000000. for x in longitudes]
                    value = []
                    for j in range(11):
                        value.append({'sample_number': sample_numbers[j],
                                      'slant_range_time': slant_range_times[j],
                                      'incident_angle': incident_angles[j],
                                      'latitude': latitudes[j],
                                      'longitude': longitudes[j]})
                elif key == 'swath_number':
                    value = value.decode('ascii').strip()
                if key != 'spare':
                    values[key] = value
                start += lengths[i]
            meta['origin']['GEOLOCATION_GRID_ADS'].append(values)
        
        lat = []
        lon = []
        for granule in meta['origin']['GEOLOCATION_GRID_ADS']:
            for group in ['first', 'last']:
                for i in range(11):
                    lat.append(granule[f'{group}_line_tie_points'][i]['latitude'])
                    lon.append(granule[f'{group}_line_tie_points'][i]['longitude'])
        
        meta['coordinates'] = list(zip(lon, lat))
        
        if meta['sensor'] == 'ASAR':
            pols = [y for x, y in origin['SPH'].items() if 'TX_RX_POLAR' in x]
            pols = [x.replace('/', '') for x in pols if len(x) == 3]
            meta['polarizations'] = sorted(pols)
        elif meta['sensor'] in ['ERS1', 'ERS2']:
            meta['polarizations'] = ['VV']
        
        meta['orbit'] = origin['SPH']['PASS'][0]
        meta['start'] = origin['MPH']['SENSING_START'].strftime('%Y%m%dT%H%M%S')
        meta['stop'] = origin['MPH']['SENSING_STOP'].strftime('%Y%m%dT%H%M%S')
        meta['spacing'] = (origin['SPH']['RANGE_SPACING'], origin['SPH']['AZIMUTH_SPACING'])
        meta['looks'] = (origin['SPH']['RANGE_LOOKS'], origin['SPH']['AZIMUTH_LOOKS'])
        meta['samples'] = origin['SPH']['LINE_LENGTH']
        meta['lines'] = origin['DSD']['MDS1']['NUM_DSR']
        
        meta['orbitNumber_abs'] = origin['MPH']['ABS_ORBIT']
        meta['orbitNumber_rel'] = origin['MPH']['REL_ORBIT']
        meta['cycleNumber'] = origin['MPH']['CYCLE']
        meta['frameNumber'] = origin['MPH']['ABS_ORBIT']
        
        incident_angles = []
        for item in meta['origin']['GEOLOCATION_GRID_ADS']:
            for key in ['first', 'last']:
                pts = item[f'{key}_line_tie_points']
                for pt in pts:
                    incident_angles.append(pt['incident_angle'])
        
        meta['incidence_nr'] = min(incident_angles)
        meta['incidence_fr'] = max(incident_angles)
        meta['incidence'] = (meta['incidence_nr'] + meta['incidence_fr']) / 2
        
        resolution_rg, resolution_az, nesz_nr, nesz_fr = \
            get_resolution_nesz(sensor=meta['sensor'], mode=meta['acquisition_mode'],
                                swath_id=origin['SPH']['SWATH'], date=meta['start'])
        
        meta['resolution'] = (resolution_rg, resolution_az)
        meta['nesz'] = (nesz_nr, nesz_fr)
        
        meta['projection'] = crsConvert(4326, 'wkt')
        
        return meta
    
    def geo_grid(
            self,
            outname: str | None = None,
            driver: str | None = None,
            overwrite: bool = True
    ) -> Vector | None:
        """
        get the geo grid as vector geometry

        Parameters
        ----------
        outname
            the name of the vector file to be written
        driver
            the output file format; needs to be defined if the format cannot
            be auto-detected from the filename extension
        overwrite
            overwrite an existing vector file?

        Returns
        -------
            the vector object if `outname` is None, None otherwise

        See also
        --------
        spatialist.vector.Vector.write
        """
        vec = Vector(driver='MEM')
        vec.addlayer('geogrid', 4326, ogr.wkbPoint)
        field_defs = [
            ("swath", ogr.OFTString),
            ("azimuthTime", ogr.OFTDateTime),
            ("slantRangeTime", ogr.OFTReal),
            ("line", ogr.OFTInteger),
            ("pixel", ogr.OFTInteger),
            ("incidenceAngle", ogr.OFTReal)
        ]
        for name, ftype in field_defs:
            field = ogr.FieldDefn(name, ftype)
            vec.layer.CreateField(field)
        
        for granule in self.meta['origin']['GEOLOCATION_GRID_ADS']:
            line_first = granule['line_num']
            line_last = granule['line_num'] + granule['num_lines'] - 1
            for group in ['first', 'last']:
                meta = {'swath': granule['swath_number'],
                        'azimuthTime': granule[f'{group}_zero_doppler_time'],
                        'line': line_first if group == 'first' else line_last}
                tp = granule[f'{group}_line_tie_points']
                for i in range(11):
                    x = tp[i]['longitude']
                    y = tp[i]['latitude']
                    geom = ogr.Geometry(ogr.wkbPoint)
                    geom.AddPoint(x, y)
                    geom.FlattenTo2D()
                    meta['slantRangeTime'] = tp[i]['slant_range_time']
                    meta['pixel'] = tp[i]['sample_number']
                    meta['incidenceAngle'] = tp[i]['incident_angle']
                    vec.addfeature(geom, fields=meta)
        geom = None
        if outname is None:
            return vec
        else:
            vec.write(outfile=outname, driver=driver, overwrite=overwrite)
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        base_file = os.path.basename(self.file).strip(r'\.zip|\.tar(?:\.gz|)')
        base_dir = os.path.basename(directory.strip('/'))
        
        outdir = directory if base_file == base_dir else os.path.join(directory, base_file)
        
        self._unpack(outdir, overwrite=overwrite, exist_ok=exist_ok)


class SAFE(ID):
    """
    Handler class for Sentinel-1 data
    
    Sensors:
        * S1A
        * S1B
        * S1C
        * S1D

    References:
        * S1-RS-MDA-52-7443 Sentinel-1 IPF Auxiliary Product Specification
        * MPC-0243 Masking "No-value" Pixels on GRD Products generated by the Sentinel-1 ESA IPF
    """
    
    def __init__(self, scene: str) -> None:
        
        self.scene = os.path.realpath(scene)
        
        self.pattern = patterns.safe
        
        self.pattern_ds = r'^s1[abcd]-' \
                          r'(?P<swath>s[1-6]|iw[1-3]?|ew[1-5]?|wv[1-2]|n[1-6])-' \
                          r'(?P<product>slc|grd|ocn)-' \
                          r'(?P<pol>hh|hv|vv|vh)-' \
                          r'(?P<start>[0-9]{8}t[0-9]{6})-' \
                          r'(?P<stop>[0-9]{8}t[0-9]{6})-' \
                          r'(?:[0-9]{6})-(?:[0-9a-f]{6})-' \
                          r'(?P<id>[0-9]{3})' \
                          r'\.xml$'
        
        self.examine(include_folders=True)
        
        if not re.match(re.compile(self.pattern), os.path.basename(self.file)):
            raise RuntimeError('folder does not match S1 scene naming convention')
        
        # scan the metadata XML file and add selected attributes to a meta dictionary
        self.meta = self.scanMetadata()
        self.meta['projection'] = crsConvert(4326, 'wkt')
        
        # register the standardized meta attributes as object attributes
        super(SAFE, self).__init__(self.meta)
        
        self.gammafiles = {'slc': [], 'pri': [], 'grd': []}
    
    def removeGRDBorderNoise(self, method: Literal['pyroSAR', 'ESA'] | str = 'pyroSAR') -> None:
        """
        mask out Sentinel-1 image border noise.
        
        Parameters
        ----------
        method
            the border noise removal method to be applied; one of the following:
            
             - 'ESA': the pure implementation as described by ESA
             - 'pyroSAR': the ESA method plus the custom pyroSAR refinement

        See Also
        --------
        :func:`~pyroSAR.S1.removeGRDBorderNoise`
        """
        S1.removeGRDBorderNoise(self, method=method)
    
    def geo_grid(
            self,
            outname: str | None = None,
            driver: str | None = None,
            overwrite: bool = True
    ) -> Vector | None:
        """
        get the geo grid as vector geometry

        Parameters
        ----------
        outname
            the name of the vector file to be written
        driver
            the output file format; needs to be defined if the format cannot
            be auto-detected from the filename extension
        overwrite
            overwrite an existing vector file?

        Returns
        -------
            the vector object if `outname` is None, None otherwise
        
        See also
        --------
        spatialist.vector.Vector.write
        """
        annotations = self.findfiles(self.pattern_ds)
        key = lambda x: re.search('-[vh]{2}-', x).group()
        groups = groupby(sorted(annotations, key=key), key=key)
        annotations = [list(value) for key, value in groups][0]
        
        vec = Vector(driver='MEM')
        vec.addlayer('geogrid', 4326, ogr.wkbPoint25D)
        field_defs = [
            ("swath", ogr.OFTString),
            ("azimuthTime", ogr.OFTDateTime),
            ("slantRangeTime", ogr.OFTReal),
            ("line", ogr.OFTInteger),
            ("pixel", ogr.OFTInteger),
            ("incidenceAngle", ogr.OFTReal),
            ("elevationAngle", ogr.OFTReal),
        ]
        for name, ftype in field_defs:
            field = ogr.FieldDefn(name, ftype)
            vec.layer.CreateField(field)
        
        for ann in annotations:
            with self.getFileObj(ann) as ann_xml:
                tree = ET.fromstring(ann_xml.read())
            swath = tree.find(".//adsHeader/swath").text
            points = tree.findall(".//geolocationGridPoint")
            for point in points:
                meta = {child.tag: child.text for child in point}
                meta["swath"] = swath
                x = float(meta.pop("longitude"))
                y = float(meta.pop("latitude"))
                z = float(meta.pop("height"))
                geom = ogr.Geometry(ogr.wkbPoint25D)
                geom.AddPoint(x, y, z)
                az_time = dateparse(meta["azimuthTime"])
                meta["azimuthTime"] = az_time.replace(tzinfo=timezone.utc)
                for key in ["slantRangeTime", "incidenceAngle", "elevationAngle"]:
                    meta[key] = float(meta[key])
                for key in ["line", "pixel"]:
                    meta[key] = int(meta[key])
                vec.addfeature(geom, fields=meta)
        geom = None
        if outname is None:
            return vec
        else:
            vec.write(outfile=outname, driver=driver, overwrite=overwrite)
    
    def getOSV(
            self,
            osvdir: str | None = None,
            osvType: Literal['POE', 'RES'] | list[Literal['POE', 'RES']] = 'POE',
            returnMatch: bool = False,
            useLocal: bool = True,
            timeout: Number | tuple[Number, Number] | None = 300,
            url_option: int = 1
    ) -> str | None:
        """
        download Orbit State Vector files for the scene

        Parameters
        ----------
        osvdir
            the directory of OSV files; subdirectories POEORB and RESORB are created automatically;
            if no directory is defined, the standard SNAP auxdata location is used
        osvType
            the type of orbit file either 'POE', 'RES' or a list of both;
            if both are selected, the best matching file will be retrieved. I.e., POE if available and RES otherwise
        returnMatch
            return the best matching orbit file?
        useLocal
            use locally existing files and do not search for files online if the right file has been found?
        timeout
            the timeout in seconds for downloading OSV files as provided to :func:`requests.get`
        url_option
            the OSV download URL option; see :meth:`pyroSAR.S1.OSV.catch` for options

        Returns
        -------
            the best matching OSV file if `returnMatch` is True or None otherwise
        
        See Also
        --------
        :class:`pyroSAR.S1.OSV`
        """
        with S1.OSV(osvdir=osvdir, timeout=timeout) as osv:
            if useLocal:
                matched = osv.match(sensor=self.sensor, timestamp=self.start,
                                    osvtype=osvType)
                if matched is not None:
                    return matched if returnMatch else None
            
            if osvType in ['POE', 'RES']:
                files = osv.catch(sensor=self.sensor, osvtype=osvType,
                                  start=self.start, stop=self.stop,
                                  url_option=url_option)
            elif sorted(osvType) == ['POE', 'RES']:
                files = osv.catch(sensor=self.sensor, osvtype='POE',
                                  start=self.start, stop=self.stop,
                                  url_option=url_option)
                if len(files) == 0:
                    files = osv.catch(sensor=self.sensor, osvtype='RES',
                                      start=self.start, stop=self.stop,
                                      url_option=url_option)
            else:
                msg = "osvType must either be 'POE', 'RES' or a list of both"
                raise TypeError(msg)
            
            osv.retrieve(files)
            
            if returnMatch:
                matched = osv.match(sensor=self.sensor, timestamp=self.start,
                                    osvtype=osvType)
                return matched
    
    def quicklook(
            self,
            outname: str,
            format: Literal['kmz'] = 'kmz',
            na_transparent: bool = True
    ) -> None:
        """
        Write a quicklook file for the scene.
        
        Parameters
        ----------
        outname
            the file to write
        format
            the quicklook format. Currently supported options:
            
             - kmz
        na_transparent
            make NA values transparent?
        """
        if self.product not in ['GRD', 'SLC']:
            msg = 'this method has only been implemented for GRD and SLC, not {}'
            raise RuntimeError(msg.format(self.product))
        
        if format != 'kmz':
            raise RuntimeError('currently only kmz is supported as format')
        kml_name = self.findfiles('map-overlay.kml')[0]
        png_name = self.findfiles('quick-look.png')[0]
        with zf.ZipFile(outname, 'w') as out:
            with self.getFileObj(kml_name) as kml_in:
                kml = kml_in.getvalue().decode('utf-8')
                kml = kml.replace('Sentinel-1 Map Overlay', self.outname_base())
                out.writestr('doc.kml', data=kml)
            with self.getFileObj(png_name) as png_in:
                if na_transparent:
                    img = Image.open(png_in)
                    img = img.convert('RGBA')
                    datas = list(img.getdata())
                    newData = []
                    for item in datas:
                        if item[0] == 0 and item[1] == 0 and item[2] == 0:
                            newData.append((0, 0, 0, 0))
                        else:
                            newData.append(item)
                    img.putdata(newData)
                    buf = BytesIO()
                    img.save(buf, format='png')
                    out.writestr('quick-look.png', buf.getvalue())
                else:
                    out.writestr('quick-look.png', data=png_in.getvalue())
    
    def resolution(self) -> tuple[float, float]:
        """
        Compute the mid-swath resolution of the Sentinel-1 product. For GRD products the resolution is expressed in
        ground range and in slant range otherwise.
        
        References:
            * https://sentinel.esa.int/web/sentinel/user-guides/sentinel-1-sar/resolutions/level-1-single-look-complex
            * https://sentinel.esa.int/web/sentinel/user-guides/sentinel-1-sar/resolutions/level-1-ground-range-detected
            * https://sentinel.esa.int/web/sentinel/user-guides/sentinel-1-sar/document-library/-/asset_publisher/1dO7RF5fJMbd/content/sentinel-1-product-definition
        
        Returns
        -------
            the resolution as (range, azimuth)
        """
        if 'resolution' in self.meta.keys():
            return self.meta['resolution']
        if self.product not in ['GRD', 'SLC']:
            msg = 'this method has only been implemented for GRD and SLC, not {}'
            raise RuntimeError(msg.format(self.product))
        
        annotations = self.findfiles(self.pattern_ds)
        key = lambda x: re.search('-[vh]{2}-', x).group()
        groups = groupby(sorted(annotations, key=key), key=key)
        annotations = [list(value) for key, value in groups][0]
        proc_pars = []  # processing parameters per sub-swath
        sp_az = []  # azimuth pixel spacings per sub-swath
        ti_az = []  # azimuth time intervals per sub-swath
        for ann in annotations:
            with self.getFileObj(ann) as ann_xml:
                tree = ET.fromstring(ann_xml.read())
                par = tree.findall('.//swathProcParams')
                proc_pars.extend(par)
                for i in range(len(par)):
                    sp_az.append(float(tree.find('.//azimuthPixelSpacing').text))
                    ti_az.append(float(tree.find('.//azimuthTimeInterval').text))
        c = 299792458.0  # speed of light
        # see Sentinel-1 product definition for Hamming window coefficients
        # and Impulse Response Width (IRW) broadening factors:
        coefficients = [0.52, 0.6, 0.61, 0.62, 0.63, 0.65, 0.70, 0.72, 0.73, 0.75]
        b_factors = [1.54, 1.32, 1.3, 1.28, 1.27, 1.24, 1.18, 1.16, 1.15, 1.13]
        resolutions_rg = []
        resolutions_az = []
        for i, par in enumerate(proc_pars):
            # computation of slant range resolution
            rg_proc = par.find('rangeProcessing')
            wrg = float(rg_proc.find('windowCoefficient').text)
            brg = float(rg_proc.find('processingBandwidth').text)
            lbrg = float(rg_proc.find('lookBandwidth').text)
            lrg = brg / lbrg
            kbrg = b_factors[coefficients.index(wrg)]
            resolutions_rg.append(0.886 * c / (2 * brg) * kbrg * lrg)
            
            # computation of azimuth resolution; yet to be checked for correctness
            az_proc = par.find('azimuthProcessing')
            waz = float(az_proc.find('windowCoefficient').text)
            baz = float(az_proc.find('processingBandwidth').text)
            lbaz = float(az_proc.find('lookBandwidth').text)
            laz = baz / lbaz
            kbaz = b_factors[coefficients.index(waz)]
            vsat = sp_az[i] / ti_az[i]
            resolutions_az.append(0.886 * vsat / baz * kbaz * laz)
        
        resolution_rg = median(resolutions_rg)
        resolution_az = median(resolutions_az)
        
        if self.meta['image_geometry'] == 'GROUND_RANGE':
            resolution_rg /= math.sin(math.radians(self.meta['incidence']))
        
        self.meta['resolution'] = resolution_rg, resolution_az
        return self.meta['resolution']
    
    def scanMetadata(self) -> MetaDict:
        with self.getFileObj(self.findfiles('manifest.safe')[0]) as input:
            manifest = input.getvalue()
        namespaces = getNamespaces(manifest)
        tree = ET.fromstring(manifest)
        
        meta = dict()
        key = 's1sarl1'
        obj_prod = tree.find('.//{}:productType'.format(key), namespaces)
        if obj_prod == None:
            key = 's1sarl2'
            obj_prod = tree.find('.//{}:productType'.format(key), namespaces)
        
        meta['product'] = obj_prod.text
        
        acqmode = tree.find('.//{}:mode'.format(key), namespaces).text
        if acqmode == 'SM':
            meta['acquisition_mode'] = tree.find('.//{}:swath'.format(key), namespaces).text
        else:
            meta['acquisition_mode'] = acqmode
        meta['acquisition_time'] = dict(
            [(x, tree.find('.//safe:{}Time'.format(x), namespaces).text) for x in ['start', 'stop']])
        meta['start'], meta['stop'] = (self.parse_date(meta['acquisition_time'][x]) for x in ['start', 'stop'])
        meta['coordinates'] = [tuple([float(y) for y in x.split(',')][::-1]) for x in
                               tree.find('.//gml:coordinates', namespaces).text.split()]
        meta['orbit'] = tree.find('.//s1:pass', namespaces).text[0]
        
        meta['orbitNumber_abs'] = int(tree.find('.//safe:orbitNumber[@type="start"]', namespaces).text)
        meta['orbitNumber_rel'] = int(tree.find('.//safe:relativeOrbitNumber[@type="start"]', namespaces).text)
        meta['cycleNumber'] = int(tree.find('.//safe:cycleNumber', namespaces).text)
        meta['frameNumber'] = int(tree.find('.//{}:missionDataTakeID'.format(key), namespaces).text)
        
        meta['orbitNumbers_abs'] = dict(
            [(x, int(tree.find('.//safe:orbitNumber[@type="{0}"]'.format(x), namespaces).text)) for x in
             ['start', 'stop']])
        meta['orbitNumbers_rel'] = dict(
            [(x, int(tree.find('.//safe:relativeOrbitNumber[@type="{0}"]'.format(x), namespaces).text)) for x in
             ['start', 'stop']])
        key_pol = './/{}:transmitterReceiverPolarisation'.format(key)
        meta['polarizations'] = [x.text for x in tree.findall(key_pol, namespaces)]
        meta['category'] = tree.find('.//{}:productClass'.format(key), namespaces).text
        family = tree.find('.//safe:familyName', namespaces).text.replace('ENTINEL-', '')
        number = tree.find('.//safe:number', namespaces).text
        meta['sensor'] = family + number
        meta['IPF_version'] = float(tree.find('.//safe:software', namespaces).attrib['version'])
        sliced = tree.find('.//{}:sliceProductFlag'.format(key), namespaces).text == 'true'
        if sliced:
            meta['sliceNumber'] = int(tree.find('.//{}:sliceNumber'.format(key), namespaces).text)
            meta['totalSlices'] = int(tree.find('.//{}:totalSlices'.format(key), namespaces).text)
        else:
            meta['sliceNumber'] = None
            meta['totalSlices'] = None
        
        if meta['product'] == 'OCN':
            meta['spacing'] = -1
            meta['samples'] = -1
            meta['lines'] = -1
        else:
            annotations = self.findfiles(self.pattern_ds)
            key = lambda x: re.search('-[vh]{2}-', x).group()
            groups = groupby(sorted(annotations, key=key), key=key)
            annotations = [list(value) for key, value in groups][0]
            ann_trees = []
            for ann in annotations:
                with self.getFileObj(ann) as ann_xml:
                    ann_trees.append(ET.fromstring(ann_xml.read()))
            
            sp_rg = [float(x.find('.//rangePixelSpacing').text) for x in ann_trees]
            sp_az = [float(x.find('.//azimuthPixelSpacing').text) for x in ann_trees]
            meta['spacing'] = (median(sp_rg), median(sp_az))
            
            looks_rg = [float(x.find('.//rangeProcessing/numberOfLooks').text) for x in ann_trees]
            looks_az = [float(x.find('.//azimuthProcessing/numberOfLooks').text) for x in ann_trees]
            meta['looks'] = (median(looks_rg), median(looks_az))
            
            samples = [x.find('.//imageAnnotation/imageInformation/numberOfSamples').text for x in ann_trees]
            meta['samples'] = sum([int(x) for x in samples])
            
            lines = [x.find('.//imageAnnotation/imageInformation/numberOfLines').text for x in ann_trees]
            meta['lines'] = sum([int(x) for x in lines])
            
            heading = median(float(x.find('.//platformHeading').text) for x in ann_trees)
            meta['heading'] = heading if heading > 0 else heading + 360
            
            incidence = [float(x.find('.//incidenceAngleMidSwath').text) for x in ann_trees]
            meta['incidence'] = median(incidence)
            
            meta['image_geometry'] = ann_trees[0].find('.//projection').text.replace(' ', '_').upper()
        
        return meta
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        outdir = os.path.join(directory, os.path.basename(self.file))
        self._unpack(outdir, overwrite=overwrite, exist_ok=exist_ok)


class TSX(ID):
    """
    Handler class for TerraSAR-X and TanDEM-X data
    
    Sensors:
        * TSX1
        * TDX1

    References:
        * TX-GS-DD-3302  TerraSAR-X Basic Product Specification Document
        * TX-GS-DD-3303  TerraSAR-X Experimental Product Description
        * TD-GS-PS-3028  TanDEM-X Experimental Product Description
        * TerraSAR-X Image Product Guide (Airbus Defence and Space)
    
    Acquisition modes:
        * ST:    Staring Spotlight
        * HS:    High Resolution SpotLight
        * HS300: High Resolution SpotLight 300 MHz
        * SL:    SpotLight
        * SM:    StripMap
        * SC:    ScanSAR
        * WS:    Wide ScanSAR
    
    Polarisation modes:
        * Single (S): all acquisition modes
        * Dual   (D): High Resolution SpotLight (HS), SpotLight (SL) and StripMap (SM)
        * Twin   (T): StripMap (SM) (experimental)
        * Quad   (Q): StripMap (SM) (experimental)
    
    Products:
        * SSC: Single Look Slant Range Complex
        * MGD: Multi Look Ground Range Detected
        * GEC: Geocoded Ellipsoid Corrected
        * EEC: Enhanced Ellipsoid Corrected
    """
    
    def __init__(self, scene: str) -> None:
        if isinstance(scene, str):
            self.scene = os.path.realpath(scene)
            
            self.pattern = patterns.tsx
            
            self.pattern_ds = r'^IMAGE_(?P<pol>HH|HV|VH|VV)_(?:SRA|FWD|AFT)_(?P<beam>[^\.]+)\.(cos|tif)$'
            self.examine(include_folders=False)
            
            if not re.match(re.compile(self.pattern), os.path.basename(self.file)):
                raise RuntimeError('folder does not match TSX scene naming convention')
            
            self.meta = self.scanMetadata()
            self.meta['projection'] = crsConvert(4326, 'wkt')
        
        super(TSX, self).__init__(self.meta)
    
    def geo_grid(
            self,
            outname: str | None = None,
            driver: str | None = None,
            overwrite: bool = True
    ) -> Vector | None:
        """
        get the geo grid as vector geometry

        Parameters
        ----------
        outname
            the name of the vector file to be written
        driver
            the output file format; needs to be defined if the format cannot
            be auto-detected from the filename extension
        overwrite
            overwrite an existing vector file?

        Returns
        -------
            the vector object if `outname` is None, None otherwise

        See also
        --------
        spatialist.vector.Vector.write
        """
        annotation = self.findfiles('GEOREF.xml')[0]
        
        vec = Vector(driver='MEM')
        vec.addlayer('geogrid', 4326, ogr.wkbPoint25D)
        field_defs = [
            ("azimuthTime", ogr.OFTDateTime),
            ("slantRangeTime", ogr.OFTReal),
            ("line", ogr.OFTInteger),
            ("pixel", ogr.OFTInteger),
            ("incidenceAngle", ogr.OFTReal),
            ("elevationAngle", ogr.OFTReal),
        ]
        for name, ftype in field_defs:
            field = ogr.FieldDefn(name, ftype)
            vec.layer.CreateField(field)
        
        with self.getFileObj(annotation) as ann_xml:
            tree = ET.fromstring(ann_xml.read())
        
        az_time_ref = tree.find(".//gridReferenceTime/tReferenceTimeUTC").text
        az_time_ref = dateparse(az_time_ref).replace(tzinfo=timezone.utc)
        
        rg_time_ref = tree.find(".//gridReferenceTime/tauReferenceTime").text
        rg_time_ref = float(rg_time_ref)
        
        points = tree.findall(".//geolocationGrid/gridPoint")
        for point in points:
            meta = {child.tag: child.text for child in point}
            x = float(meta.pop("lon"))
            y = float(meta.pop("lat"))
            z = float(meta.pop("height"))
            geom = ogr.Geometry(ogr.wkbPoint25D)
            geom.AddPoint(x, y, z)
            meta["azimuthTime"] = az_time_ref + timedelta(seconds=float(meta.pop("t")))
            meta["slantRangeTime"] = rg_time_ref + float(meta.pop("tau"))
            meta["line"] = int(meta.pop("row"))
            meta["pixel"] = int(meta.pop("col"))
            meta["incidenceAngle"] = float(meta.pop("inc"))
            meta["elevationAngle"] = float(meta.pop("elev"))
            vec.addfeature(geom, fields=meta)
        geom = None
        if outname is None:
            return vec
        else:
            vec.write(outfile=outname, driver=driver, overwrite=overwrite)
            vec.close()
    
    def scanMetadata(self) -> MetaDict:
        annotation = self.getFileObj(self.file).getvalue()
        namespaces = getNamespaces(annotation)
        tree = ET.fromstring(annotation)
        meta = dict()
        meta['sensor'] = tree.find('.//generalHeader/mission', namespaces).text.replace('-', '')
        meta['product'] = tree.find('.//orderInfo/productVariant', namespaces).text
        meta['orbit'] = tree.find('.//missionInfo/orbitDirection', namespaces).text[0]
        meta['polarizations'] = [x.text for x in
                                 tree.findall('.//acquisitionInfo/polarisationList/polLayer', namespaces)]
        
        meta['orbitNumber_abs'] = int(tree.find('.//missionInfo/absOrbit', namespaces).text)
        meta['orbitNumber_rel'] = int(tree.find('.//missionInfo/relOrbit', namespaces).text)
        meta['cycleNumber'] = int(tree.find('.//missionInfo/orbitCycle', namespaces).text)
        meta['frameNumber'] = int(tree.find('.//inputData/uniqueDataTakeID', namespaces).text)
        
        meta['acquisition_mode'] = tree.find('.//acquisitionInfo/imagingMode', namespaces).text
        meta['start'] = self.parse_date(tree.find('.//sceneInfo/start/timeUTC', namespaces).text)
        meta['stop'] = self.parse_date(tree.find('.//sceneInfo/stop/timeUTC', namespaces).text)
        spacing_row = float(tree.find('.//imageDataInfo/imageRaster/rowSpacing', namespaces).text)
        spacing_col = float(tree.find('.//imageDataInfo/imageRaster/columnSpacing', namespaces).text)
        meta['spacing'] = (spacing_col, spacing_row)
        meta['samples'] = int(tree.find('.//imageDataInfo/imageRaster/numberOfColumns', namespaces).text)
        meta['lines'] = int(tree.find('.//imageDataInfo/imageRaster/numberOfRows', namespaces).text)
        rlks = float(tree.find('.//imageDataInfo/imageRaster/rangeLooks', namespaces).text)
        azlks = float(tree.find('.//imageDataInfo/imageRaster/azimuthLooks', namespaces).text)
        meta['looks'] = (rlks, azlks)
        meta['incidence'] = float(tree.find('.//sceneInfo/sceneCenterCoord/incidenceAngle', namespaces).text)
        
        meta['heading'] = float(tree.find('.//sceneInfo/headingAngle', namespaces).text)
        
        geocs = self.getFileObj(self.findfiles('GEOREF.xml')[0]).getvalue()
        tree = ET.fromstring(geocs)
        pts = tree.findall('.//gridPoint')
        lat = [float(x.find('lat').text) for x in pts]
        lon = [float(x.find('lon').text) for x in pts]
        # shift lon in case of west direction.
        lon = [x - 360 if x > 180 else x for x in lon]
        meta['coordinates'] = list(zip(lon, lat))
        
        return meta
    
    def unpack(self, directory: str, overwrite: bool = False, exist_ok: bool = False) -> None:
        match = self.findfiles(self.pattern, True)
        header = [x for x in match if not x.endswith('xml') and 'iif' not in x][0].replace(self.scene, '').strip('/')
        outdir = os.path.join(directory, os.path.basename(header))
        self._unpack(outdir, offset=header, overwrite=overwrite, exist_ok=exist_ok)


class TDM(TSX):
    """
    Handler class for TerraSAR-X and TanDEM-X experimental data
    
    Sensors:
        * TDM1

    References:
        * TD-GS-PS-3028  TanDEM-X Experimental Product Description
    
    Acquisition modes:
        * HS:    High Resolution SpotLight
        * SL:    SpotLight
        * SM:    StripMap
    
    Polarisation modes:
        * Single (S): all acquisition modes
        * Dual   (D): High Resolution SpotLight (HS), SpotLight (SL) and StripMap (SM)
        * Twin   (T): StripMap (SM) (experimental)
        * Quad   (Q): StripMap (SM) (experimental)
    
    Products:
        * CoSSCs: (bi-static) SAR co-registered single look slant range complex products (CoSSCs)


    Examples
    ----------
    Ingest all Tandem-X Bistatic scenes in a directory and its sub-directories into the database:

    >>> from pyroSAR import Archive, identify
    >>> from spatialist.ancillary import finder
    >>> dbfile = '/.../scenelist.db'
    >>> archive_tdm = '/.../TDM/'
    >>> scenes_tdm = finder(archive_tdm, [r'^TDM1.*'], foldermode=2, regex=True, recursive=True)
    >>> with Archive(dbfile) as archive:
    >>>     archive.insert(scenes_tdm)
    """
    
    def __init__(self, scene: str) -> None:
        self.scene = os.path.realpath(scene)
        
        self.pattern = patterns.tdm
        
        self.pattern_ds = r'^IMAGE_(?P<pol>HH|HV|VH|VV)_(?:SRA|FWD|AFT)_(?P<beam>[^\.]+)\.(cos|tif)$'
        self.examine(include_folders=False)
        
        if not re.match(re.compile(self.pattern), os.path.basename(self.file)):
            raise RuntimeError('folder does not match TDM scene naming convention')
        
        self.meta = self.scanMetadata()
        self.meta['projection'] = crsConvert(4326, 'wkt')
        
        super(TDM, self).__init__(self.meta)
    
    def scanMetadata(self) -> MetaDict:
        annotation = self.getFileObj(self.file).getvalue()
        namespaces = getNamespaces(annotation)
        tree = ET.fromstring(annotation)
        meta = dict()
        meta['sensor'] = tree.find('.//commonAcquisitionInfo/missionID', namespaces).text.replace('-', '')
        meta['product'] = tree.find('.//productInfo/productType', namespaces).text
        meta['SAT1'] = tree.find('.//commonAcquisitionInfo/satelliteIDsat1', namespaces).text
        meta['SAT2'] = tree.find('.//commonAcquisitionInfo/satelliteIDsat2', namespaces).text
        meta['inSARmasterID'] = tree.find('.//commonAcquisitionInfo/inSARmasterID', namespaces).text
        pattern = './/commonAcquisitionInfo/satelliteID{}'.format(meta['inSARmasterID'].lower())
        meta['inSARmaster'] = tree.find(pattern, namespaces).text.replace('-', '')
        
        pattern = './/commonAcquisitionInfo/operationsInfo/acquisitionItemID'
        meta['acquisitionItemID'] = int(tree.find(pattern, namespaces).text)
        
        meta['effectiveBaseline'] = float(tree.find('.//acquisitionGeometry/effectiveBaseline', namespaces).text)
        meta['heightOfAmbiguity'] = float(tree.find('.//acquisitionGeometry/heightOfAmbiguity', namespaces).text)
        meta['distanceActivePos'] = float(tree.find('.//acquisitionGeometry/distanceActivePos', namespaces).text)
        meta['distanceTracks'] = float(tree.find('.//acquisitionGeometry/distanceTracks', namespaces).text)
        
        meta['cooperativeMode'] = tree.find('.//commonAcquisitionInfo/cooperativeMode', namespaces).text
        
        if meta['cooperativeMode'].lower() == "bistatic":
            meta['bistatic'] = True
        else:
            meta['bistatic'] = False
        
        meta['orbit'] = tree.find('.//acquisitionGeometry/orbitDirection', namespaces).text[0]
        
        pattern = ".//productComponents/component[@componentClass='imageData']/file/location/name"
        elements = tree.findall(pattern, )
        self.primary_scene = os.path.join(self.scene, elements[0].text)
        self.secondary_scene = os.path.join(self.scene, elements[1].text)
        meta["SAT1"] = TSX(self.primary_scene).scanMetadata()
        meta["SAT2"] = TSX(self.secondary_scene).scanMetadata()
        
        meta['start'] = self.parse_date(tree.find('.//orbitHeader/firstStateTime/firstStateTimeUTC', namespaces).text)
        meta['stop'] = self.parse_date(tree.find('.//orbitHeader/lastStateTime/lastStateTimeUTC', namespaces).text)
        meta['samples'] = int(tree.find('.//coregistration/coregRaster/samples', namespaces).text)
        meta['lines'] = int(tree.find('.//coregistration/coregRaster/lines', namespaces).text)
        rlks = float(tree.find('.//processingInfo/inSARProcessing/looks/range', namespaces).text)
        azlks = float(tree.find('.//processingInfo/inSARProcessing/looks/azimuth', namespaces).text)
        meta['looks'] = (rlks, azlks)
        meta['incidence'] = float(tree.find('.//commonSceneInfo/sceneCenterCoord/incidenceAngle', namespaces).text)
        
        meta['orbit'] = meta[meta['inSARmasterID']]['orbit']
        meta['polarizations'] = meta[meta['inSARmasterID']]['polarizations']
        
        meta['orbitNumber_abs'] = meta[meta['inSARmasterID']]['orbitNumber_abs']
        meta['orbitNumber_rel'] = meta[meta['inSARmasterID']]['orbitNumber_rel']
        meta['cycleNumber'] = meta[meta['inSARmasterID']]['cycleNumber']
        meta['frameNumber'] = meta[meta['inSARmasterID']]['frameNumber']
        
        meta['acquisition_mode'] = meta[meta['inSARmasterID']]['acquisition_mode']
        meta['start'] = meta[meta['inSARmasterID']]['start']
        meta['stop'] = meta[meta['inSARmasterID']]['stop']
        meta['spacing'] = meta[meta['inSARmasterID']]['spacing']
        meta['samples'] = meta[meta['inSARmasterID']]['samples']
        meta['lines'] = meta[meta['inSARmasterID']]['lines']
        meta['looks'] = meta[meta['inSARmasterID']]['looks']
        meta['incidence'] = meta[meta['inSARmasterID']]['incidence']
        
        pts = tree.findall('.//sceneCornerCoord')
        lat = [float(x.find('lat').text) for x in pts]
        lon = [float(x.find('lon').text) for x in pts]
        # shift lon in case of west direction.
        lon = [x - 360 if x > 180 else x for x in lon]
        meta['coordinates'] = list(zip(lon, lat))
        
        return meta


def getFileObj(scene: str, filename: str) -> BytesIO:
    """
    Load a file in a SAR scene archive into a readable file object.

    Parameters
    ----------
    scene
        the scene archive. Can be either a directory or a compressed archive of type `zip` or `tar.gz`.
    filename
        the name of a file in the scene archive, easiest to get with method :meth:`~ID.findfiles`

    Returns
    -------
        a file object
    """
    membername = filename.replace(scene, '').strip(r'\/')
    
    if not os.path.exists(scene):
        raise RuntimeError('scene does not exist')
    
    if os.path.isdir(scene):
        obj = BytesIO()
        with open(filename, 'rb') as infile:
            obj.write(infile.read())
        obj.seek(0)
    
    # the scene consists of a single file
    elif os.path.isfile(scene) and scene == filename:
        obj = BytesIO()
        with open(filename, 'rb') as infile:
            obj.write(infile.read())
        obj.seek(0)
    
    elif zf.is_zipfile(scene):
        obj = BytesIO()
        with zf.ZipFile(scene, 'r') as zip:
            obj.write(zip.open(membername).read())
        obj.seek(0)
    
    elif tf.is_tarfile(scene):
        obj = BytesIO()
        tar = tf.open(scene, 'r:gz')
        obj.write(tar.extractfile(membername).read())
        tar.close()
        obj.seek(0)
    else:
        raise RuntimeError('input must be either a file name or a location in an zip or tar archive')
    return obj


def parse_date(x: str | datetime) -> str:
    """
    this function gathers known time formats provided in the different SAR products and converts them to a common
    standard of the form YYYYMMDDTHHMMSS

    Parameters
    ----------
    x
        the time stamp to be converted

    Returns
    -------
        the converted time stamp in format YYYYmmddTHHMMSS
    """
    if isinstance(x, datetime):
        return x.strftime('%Y%m%dT%H%M%S')
    elif isinstance(x, str):
        for timeformat in ['%d-%b-%Y %H:%M:%S.%f',
                           '%Y%m%d%H%M%S%f',
                           '%Y-%m-%dT%H:%M:%S.%f',
                           '%Y-%m-%dT%H:%M:%S.%fZ',
                           '%Y%m%d %H:%M:%S.%f']:
            try:
                return strftime('%Y%m%dT%H%M%S', strptime(x, timeformat))
            except (TypeError, ValueError):
                continue
        raise ValueError('unknown time format; check function parse_date')
    else:
        raise ValueError('input must be either a string or a datetime object')
