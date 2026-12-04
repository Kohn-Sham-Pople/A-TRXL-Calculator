"""Real Gaussian 16 user outputs and pinned public outputs; no generated output fixtures."""
from pathlib import Path
from collections import Counter
import os,hashlib,json
import numpy as np
import pytest
import cclib
from atrxl.gaussian_parser import parse_geometry
from atrxl.geometry import GeometryError
DATA=Path(os.environ.get('ATRXL_TEST_DATA','/workspace/atrxl-v2-testdata'))

def required(path):
 if not path.exists(): pytest.skip('External real Gaussian sample absent: '+str(path))
 return path

@pytest.fixture(scope='module')
def user_opt(): return parse_geometry(required(DATA/'user/opt.out'))
@pytest.fixture(scope='module')
def user_irc(): return parse_geometry(required(DATA/'user/irc.out'))
@pytest.fixture(scope='module')
def user_scan(): return parse_geometry(required(DATA/'user/scan.out'))

def test_actual_g16_opt_link_jobs_energy_and_convergence(user_opt):
 assert len(user_opt)==31 and {f.job_index for f in user_opt}=={0,1}
 assert sum(f.convergence_status=='converged' for f in user_opt)==1
 assert user_opt[-1].calculation_type=='Single Point' and user_opt[-1].convergence_status!='converged'
 assert all(len(f.elements)==30 for f in user_opt)
 native=cclib.io.ccread(str(DATA/'user/opt.out'))
 np.testing.assert_allclose([f.energy_value for f in user_opt],native.scfenergies,rtol=0,atol=1e-8)
 assert all(f.energy_unit=='eV' for f in user_opt)
 assert len({f.frame_id for f in user_opt})==31


def test_actual_g16_reverse_irc_accepted_vs_corrector_geometry(user_irc):
 ends=[f for f in user_irc if f.metadata['role']=='irc_endpoint']
 intermediates=[f for f in user_irc if f.metadata['role']=='irc_intermediate']
 assert len(ends)==92 and len(intermediates)==138
 assert [f.metadata['irc_point_number'] for f in ends]==list(range(1,93))
 assert all(f.irc_direction=='reverse' for f in ends+intermediates)
 assert all(f.convergence_status=='irc_corrector_converged' for f in ends)
 assert np.all(np.diff([f.scan_coordinate for f in ends])<0)
 assert ends[0].scan_coordinate==-.10726 and ends[-1].scan_coordinate==-9.87694
 assert sum(f.energy_value is not None for f in user_irc)==137
 assert all(f.energy_value is None for f in ends)  # do not shift 137 energies over 138 evaluated coords / 92 corrected endpoints
 assert all(f.metadata['corrected_endpoint_energy_raw'] is not None for f in ends)
 assert all(f.metadata['ts_reference']!='explicit point zero' for f in ends)
 assert len({f.frame_id for f in user_irc})==230


def test_actual_g16_two_dimensional_relaxed_scan(user_scan):
 assert len(user_scan)==2128
 ends=[f for f in user_scan if f.metadata.get('role')=='scan_endpoint']
 failed=[f for f in user_scan if f.metadata.get('role')=='scan_failed_endpoint']
 assert len(ends)==225 and len(failed)==3
 assert sorted(f.metadata['scan_point_index'] for f in ends+failed)==list(range(228))
 assert all(len(f.scan_coordinate)==2 and len(f.metadata['scannames'])==2 for f in ends+failed)
 assert all(f.convergence_status=='converged' for f in ends)
 assert all(f.convergence_status=='unconverged' for f in failed)
 assert all(f.energy_value is not None and f.energy_unit=='eV' for f in user_scan)
 assert all(f.metadata['scan_point_mapping'].startswith('explicit Gaussian') for f in ends)

@pytest.mark.parametrize('filename,kind,min_frames',[('dvb_sp.out','Single Point',1),('water_neutral_nbo_opt.out','Optimization',4),('dvb_gopt_unconverged.log','Optimization',5),('dvb_scan_revA.02.log','Relaxed Scan',63),('ansaBPFP2_acetylene_ircf_LQA.out','IRC',103),('dvb_scan_unrelaxed.log','Unrelaxed Scan',1)])
def test_pinned_public_real_gaussian_outputs(filename,kind,min_frames):
 frames=parse_geometry(required(DATA/'public'/filename))
 assert len(frames)>=min_frames and all(f.calculation_type==kind for f in frames)
 if 'unconverged' in filename: assert any(f.convergence_status=='unconverged' for f in frames)
 if filename=='water_neutral_nbo_opt.out': assert frames[-1].convergence_status=='converged'
 if 'ircf' in filename: assert any(f.irc_direction=='forward' and f.metadata['role']=='irc_endpoint' for f in frames)
 if 'scan' in filename: assert any(f.metadata.get('role')=='scan_endpoint' for f in frames)

@pytest.mark.parametrize('extension',['gjf','com'])
def test_cartesian_input_and_multilink(extension):
 root=Path(__file__).resolve().parents[1]
 text=(root/'examples/cartesian.gjf').read_text()
 fs=parse_geometry((text+'\n--Link1--\n'+text).encode(),'example.'+extension)
 assert len(fs)==2 and [f.job_index for f in fs]==[0,1] and fs[0].elements==('C','O')
 assert fs[0].energy_value is None and fs[0].convergence_status=='unknown'


def test_real_cartesian_input_and_reject_real_zmatrix():
 fs=parse_geometry(required(DATA/'public/dvb_scan_relaxed.gjf'));assert len(fs[0].elements)>2
 with pytest.raises(GeometryError): parse_geometry(required(DATA/'public/1615.gjf'))

@pytest.mark.parametrize('data,name',[(b'garbage','bad.out'),(b'Entering Gaussian System\n truncated','bad.log'),(b'1\ncomment\nC NaN 0 0\n','bad.xyz'),(b'# geom=allcheck\n\ntitle\n\n0 1\n','bad.com'),(b'1\ncomment\n','bad.xyz'),(b'unknown','file.fchk')])
def test_invalid_and_incomplete_inputs_explicit(data,name):
 with pytest.raises((GeometryError,ValueError)): parse_geometry(data,name)


def test_real_incomplete_opt_not_converged():
 fs=parse_geometry(required(DATA/'public/stopiter_gaussian.out'))
 assert all(f.convergence_status!='converged' for f in fs)
 assert all(not f.metadata['job_normal_termination'] for f in fs)


def test_public_sources_have_recorded_original_hashes():
 manifest=json.loads(required(DATA/'public/manifest.json').read_text())
 for item in manifest: assert hashlib.sha256((DATA/'public'/item['file']).read_bytes()).hexdigest()==item['sha256']

def test_explicit_gaussian_input_length_units_not_silently_assumed():
 text='#p SP Units=(Bohr)\n\nCartesian input\n\n0 1\nC 0 0 0\nO 2 0 0\n\n'
 frame=parse_geometry(text,'bohr.com')[0]
 from cclib.parser.utils import convertor
 assert frame.coordinates_angstrom[1,0]==convertor(2.,'bohr','Angstrom')
 with pytest.raises(GeometryError): parse_geometry(text.replace('(Bohr)','unrecognized'),'bad.gjf')
