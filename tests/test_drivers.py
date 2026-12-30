import pyroSAR

import pytest
import platform
import tarfile as tf
import zipfile as zf
import os
import shutil
from datetime import datetime
from io import BytesIO
from spatialist import Vector
from sqlalchemy import Table, MetaData, Column, Integer, String
from geoalchemy2 import Geometry

metadata = MetaData()

mytable = Table('mytable', metadata,
                Column('mytable_id', Integer, primary_key=True),
                Column('value', String(50)),
                Column('shape', Geometry('POLYGON', srid=4326)))


@pytest.fixture()
def testcases():
    cases = {
        's1': {
            'acquisition_mode': 'IW',
            'bbox_area': 7.573045244595988,
            'compression': 'zip',
            'corners': {'ymax': 52.183979, 'ymin': 50.295261, 'xmin': 8.017178, 'xmax': 12.0268},
            'lines': 16685,
            'orbit': 'A',
            'outname': 'S1A__IW___A_20150222T170750',
            'polarizations': ['VV', 'VH'],
            'product': 'GRD',
            'samples': 25368,
            'sensor': 'S1A',
            'spacing': (10.0, 9.998647),
            'start': '20150222T170750',
            'stop': '20150222T170815'
        },
        'psr2': {
            'acquisition_mode': 'FBD',
            'compression': 'zip',
            'corners': {'xmin': -62.9005207, 'xmax': -62.1629744, 'ymin': -11.4233051, 'ymax': -10.6783401},
            'lines': 13160,
            'orbit': 'A',
            'outname': 'PSR2_FBD__A_20140909T043342',
            'polarizations': ['HH', 'HV'],
            'product': '1.5',
            'samples': 12870,
            'sensor': 'PSR2',
            'spacing': (6.25, 6.25),
            'start': '20140909T043342',
            'stop': '20140909T043352'
        }
    }
    return cases


@pytest.fixture
def scene(testcases, testdata, request):
    case = testcases[request.param]
    case['pyro'] = pyroSAR.identify(testdata[request.param])
    return case


@pytest.mark.parametrize('scene', ['s1', 'psr2'], indirect=True)
def test_attributes(scene):
    assert scene['pyro'].acquisition_mode == scene['acquisition_mode']
    assert scene['pyro'].compression == scene['compression']
    assert scene['pyro'].getCorners() == pytest.approx(scene['corners'])
    assert scene['pyro'].lines == scene['lines']
    assert scene['pyro'].outname_base() == scene['outname']
    assert scene['pyro'].orbit == scene['orbit']
    assert scene['pyro'].polarizations == scene['polarizations']
    assert scene['pyro'].product == scene['product']
    assert scene['pyro'].samples == scene['samples']
    assert scene['pyro'].start == scene['start']
    assert scene['pyro'].stop == scene['stop']
    assert scene['pyro'].sensor == scene['sensor']
    assert scene['pyro'].spacing == scene['spacing']


def test_identify_fail(testdir, testdata):
    with pytest.raises(OSError):
        pyroSAR.identify(os.path.join(testdir, 'foobar'))
    with pytest.raises(RuntimeError):
        pyroSAR.identify(testdata['tif'])


def test_identify_many_fail(testdata):
    assert pyroSAR.identify_many([testdata['tif']]) == []


def test_filter_processed(tmp_path, testdata):
    scene = pyroSAR.identify(testdata['s1'])
    assert len(pyroSAR.filter_processed([scene], str(tmp_path))) == 1


def test_parse_date():
    with pytest.raises(ValueError):
        print(pyroSAR.parse_date(1))
    with pytest.raises(ValueError):
        print(pyroSAR.parse_date('foobar'))
    assert pyroSAR.parse_date(datetime(2006, 11, 21)) == '20061121T000000'


def test_export2dict():
    pass


def test_getFileObj(tmp_path, testdata):
    scene = pyroSAR.identify(testdata['s1'])
    if platform.system() == 'Windows':
        directory = u'\\\\?\\' + str(tmp_path)
    else:
        directory = str(tmp_path)
    scene.unpack(directory)
    scene = pyroSAR.identify(scene.scene)
    item = scene.findfiles('manifest.safe')[0]
    assert os.path.basename(item) == 'manifest.safe'
    assert isinstance(scene.getFileObj(item).read(), (bytes, str))
    
    filename = os.path.join(str(tmp_path), os.path.basename(testdata['s1'].replace('zip', 'tar.gz')))
    with tf.open(filename, 'w:gz') as tar:
        tar.add(scene.scene, arcname=os.path.basename(scene.scene))
    # test error if scene is not a directory, zip or tar
    with pytest.raises(RuntimeError):
        pyroSAR.getFileObj(scene=os.path.join(scene.scene, 'manifest.safe'), filename='bar')
    scene = pyroSAR.identify(filename)
    assert scene.compression == 'tar'
    item = scene.findfiles('manifest.safe')[0]
    assert isinstance(scene.getFileObj(item).read(), (bytes, str))
    with pytest.raises(RuntimeError):
        pyroSAR.getFileObj('foo', 'bar')


def test_scene(tmp_path, testdata):
    id = pyroSAR.identify(testdata['s1'])
    assert isinstance(id.export2dict(), dict)
    with pytest.raises(RuntimeError):
        assert isinstance(id.gdalinfo(), dict)
    id.summary()
    id.bbox(outname=os.path.join(str(tmp_path), 'bbox_test.shp'), overwrite=True)
    assert id.is_processed(str(tmp_path)) is False
    id.unpack(str(tmp_path), overwrite=True)
    assert id.compression is None
    with pytest.raises(RuntimeError):
        id.getGammaImages()
    assert id.getGammaImages(id.scene) == []
    id = pyroSAR.identify(testdata['psr2'])
    assert id.getCorners() == pytest.approx({
        'xmax': -62.1629744, 'xmin': -62.9005207,
        'ymax': -10.6783401, 'ymin': -11.4233051
    })


@pytest.mark.parametrize('case', ['zip_parent', 'zip_absolute', 'tar_parent', 'tar_link'])
def test_unpack_outside(tmp_path, testdata, case):
    outside = tmp_path / 'outside.txt'
    archive = tmp_path / os.path.basename(testdata['s1'])
    shutil.copy(testdata['s1'], archive)
    with zf.ZipFile(archive) as obj:
        safe = obj.namelist()[0].split('/')[0]
    if case.startswith('zip'):
        member = {'zip_parent': '../../outside.txt',
                  'zip_absolute': outside.as_posix()}[case]
        with zf.ZipFile(archive, 'a') as obj:
            obj.writestr(f'{safe}/{member}', 'content')
    else:
        scene = pyroSAR.identify(str(archive))
        scene.unpack(str(tmp_path / 'source'))
        archive = archive.with_suffix('.tar.gz')
        with tf.open(archive, 'w:gz') as obj:
            obj.add(scene.scene, arcname=safe)
            member = '../../../outside.txt'
            if case == 'tar_link':
                link = tf.TarInfo(f'{safe}/link')
                link.type = tf.SYMTYPE
                link.linkname = str(tmp_path)
                obj.addfile(link)
                member = 'link/outside.txt'
            info = tf.TarInfo(f'{safe}/{member}')
            info.size = len(b'content')
            obj.addfile(info, BytesIO(b'content'))
    
    scene = pyroSAR.identify(str(archive))
    target = tmp_path / 'target'
    with pytest.raises(RuntimeError, match='refusing to unpack'):
        scene.unpack(str(target), exist_ok=True)
    assert not outside.exists()
    # an incomplete scene directory would be accepted by the next call with exist_ok=True
    assert list(target.iterdir()) == []
    assert scene.scene == str(archive)


datasets = ['asar', 'ers1_esa', 'ers1_ceos', 'psr2', 's1']


@pytest.mark.parametrize('dataset', datasets)
def test_geometry(testdata, dataset):
    scene = pyroSAR.identify(testdata[dataset])
    with scene.geometry() as geom:
        assert isinstance(geom, Vector)


datasets = ['asar', 'ers1_esa', 's1']


@pytest.mark.parametrize('dataset', datasets)
def test_geo_grid(tmp_path, testdata, dataset):
    scene = pyroSAR.identify(testdata[dataset])
    with scene.geo_grid() as geom:
        assert isinstance(geom, Vector)
    out = tmp_path / "geogrid.gpkg"
    scene.geo_grid(outname=str(out))
    assert out.exists()
