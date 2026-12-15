import os
import pytest
from pyroSAR.examine import ExamineSnap, SnapProperties


def test_snap_identify_incomplete_etc(tmp_path, monkeypatch):
    # a 'snap' executable whose 'etc' directory does not contain
    # the SNAP configuration files must not be identified as SNAP
    root = tmp_path / 'not-snap'
    (root / 'bin').mkdir(parents=True)
    (root / 'etc').mkdir()
    for name in ['snap', 'gpt']:
        exe = root / 'bin' / name
        exe.write_text('#!/bin/sh\n')
        exe.chmod(0o755)
    monkeypatch.setenv('PATH', str(root / 'bin'))
    snap = ExamineSnap.__new__(ExamineSnap)
    snap._ExamineSnap__identify_snap()
    assert 'path' not in snap.__dict__


def test_snap_config(tmpdir):
    conf_snap = ExamineSnap()
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    path = os.path.join(os.path.expanduser('~'), '.snap', 'etc', 'snap.properties')
    assert conf.userpath_properties == path
    conf.userpath = str(tmpdir)
    assert conf.userpath == tmpdir
    with pytest.raises(TypeError):
        conf.userpath = tmpdir
    with pytest.raises(KeyError):
        conf['foobar'] = str(tmpdir)
    ###########################################################################
    # check that the type is preserved when setting values
    conf['snap.jai.tileCacheSize'] = 2048
    assert conf['snap.jai.tileCacheSize'] == 2048
    assert isinstance(conf['snap.jai.tileCacheSize'], int)
    
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    assert conf['snap.jai.tileCacheSize'] == 2048
    assert isinstance(conf['snap.jai.tileCacheSize'], int)
    
    conf['snap.jai.tileCacheSize'] = 2048.
    assert isinstance(conf['snap.jai.tileCacheSize'], float)
    
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    assert conf['snap.jai.tileCacheSize'] == 2048.
    assert isinstance(conf['snap.jai.tileCacheSize'], float)
    
    conf['snap.jai.tileCacheSize'] = None
    assert conf['snap.jai.tileCacheSize'] is None
    
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    assert conf['snap.jai.tileCacheSize'] is None
    
    conf['snap.jai.tileCacheSize'] = True
    assert conf['snap.jai.tileCacheSize'] is True
    
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    assert conf['snap.jai.tileCacheSize'] is True
    ###########################################################################
    # check that a path can correctly be written and read
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    conf['snap.userdir'] = str(tmpdir / '.snap')
    
    conf = SnapProperties(path=os.path.dirname(conf_snap.etc))
    assert conf['snap.userdir'] == str(tmpdir / '.snap')


def test_snap_properties_defaults(tmp_path, monkeypatch):
    # without a SNAP installation, the default files delivered
    # with pyroSAR define the valid keys
    home = tmp_path / 'home'
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.setenv('USERPROFILE', str(home))
    no_snap = tmp_path / 'no-snap'
    no_snap.mkdir()
    user_etc = home / '.snap' / 'etc'
    
    conf = SnapProperties(path=str(no_snap))
    for key in ['snap.userdir', 'snap.jai.tileCacheSize',
                'AuxDataPath', 'default_options']:
        assert key in conf.keys()
    # unknown keys are still rejected
    with pytest.raises(KeyError):
        conf['foobar'] = 'x'
    # the bundled snap.conf must not be written to the user directory
    assert not (user_etc / 'snap.conf').exists()
    
    conf['snap.jai.tileCacheSize'] = 2048
    assert 'snap.jai.tileCacheSize = 2048' in (user_etc / 'snap.properties').read_text()
    assert SnapProperties(path=str(no_snap))['snap.jai.tileCacheSize'] == 2048


def test_snap_properties_installed(tmp_path, monkeypatch):
    # the files of a SNAP installation take priority over the bundled defaults
    home = tmp_path / 'home'
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.setenv('USERPROFILE', str(home))
    install = tmp_path / 'esa-snap'
    (install / 'etc').mkdir(parents=True)
    (install / 'etc' / 'snap.properties').write_text('snap.jai.defaultTileSize=256\n')
    (install / 'etc' / 'snap.auxdata.properties').write_text('#AuxDataPath = /default\n')
    (install / 'etc' / 'snap.conf').write_text(
        'default_options="--branding snap -J-Xverify:none -J-Xms256M"\n')
    
    conf = SnapProperties(path=str(install))
    assert conf['snap.jai.defaultTileSize'] == 256
    # the deprecated JVM option is removed and the result written to the user config
    assert conf['default_options'] == ['--branding', 'snap', '-J-Xms256M']
    user_conf = home / '.snap' / 'etc' / 'snap.conf'
    assert '-J-Xverify:none' not in user_conf.read_text()


def test_snap_properties_user_auxdata(tmp_path, monkeypatch):
    # a key defined in the user's snap.auxdata.properties must be
    # written back to that file and not to snap.properties
    home = tmp_path / 'home'
    monkeypatch.setenv('HOME', str(home))
    monkeypatch.setenv('USERPROFILE', str(home))
    install = tmp_path / 'esa-snap'
    (install / 'etc').mkdir(parents=True)
    (install / 'etc' / 'snap.properties').write_text('#snap.userdir=\n')
    (install / 'etc' / 'snap.auxdata.properties').write_text('#AuxDataPath = /default\n')
    (install / 'etc' / 'snap.conf').write_text('default_userdir="${HOME}/.snap/system"\n')
    user_etc = home / '.snap' / 'etc'
    user_etc.mkdir(parents=True)
    (user_etc / 'snap.auxdata.properties').write_text('AuxDataPath = /old\n')
    
    conf = SnapProperties(path=str(install))
    assert conf['AuxDataPath'] == '/old'
    conf['AuxDataPath'] = '/new'
    assert not (user_etc / 'snap.properties').exists()
    assert 'AuxDataPath = /new' in (user_etc / 'snap.auxdata.properties').read_text()
    assert SnapProperties(path=str(install))['AuxDataPath'] == '/new'
