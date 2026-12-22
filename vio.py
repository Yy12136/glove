"""LV2 RGB stereo + CS0 to Basalt VIO. No reference trajectory input."""
import argparse
import binascii
import json
import struct
import subprocess
import sys
import time
from pathlib import Path

import cv2
import numpy as np
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parent


def frames(stream):
    while head := stream.read(10):
        magic, _, code, n = struct.unpack('<3sBHI', head)
        if magic != b'LV\x02' or n > 2_000_000:
            raise ValueError('Invalid LV2 header')
        p = stream.read(n)
        end = stream.read(3)
        if len(p) != n or len(end) != 3 or end[0] != 253 or (
                binascii.crc_hqx(head+p+end[:1], 65535) != int.from_bytes(end[1:], 'little')):
            raise ValueError('LV2 truncation or CRC mismatch')
        yield code, p


def prepare(meta, calibration, out, grid):
    if (meta['device_id'] != calibration['device_id'] or calibration['reference_frame']['cs'] != 0
            or meta['imu_calibration']['mode'] != 'calibrated'
            or meta['node_mapping']['imu_cs_to_node']['0'] != 0):
        raise ValueError('Device/CS0 mismatch or IMU not calibrated')
    b = dict(T_imu_cam=[], intrinsics=[], resolution=[[1280,1024]]*2,
             calib_accel_bias=[0.]*9, calib_gyro_bias=[0.]*12, cam_time_offset_ns=0,
             imu_update_rate=460.66, accel_noise_std=[.002]*3, gyro_noise_std=[.0001]*3,
             accel_bias_std=[.001]*3, gyro_bias_std=[.0001]*3,
             vignette=[dict(value0=0, value1=10000000000, value2=[[1.]]*16)]*2)
    shifts = []
    for i in (1,3):
        c = calibration['cameras'][i]
        if (c['camera_id'] != i or c['model'] != 'opencv_fisheye'
                or c['postprocess_rotation_degrees'] != 0 or c['D_order'] != ['k1','k2','k3','k4']):
            raise ValueError('Expected CAM1/3 in KB4 output coordinates')
        K = np.array(c['K'])
        A = np.linalg.inv(c['T_cam_imu'])
        pose = np.r_[A[:3,3], Rotation.from_matrix(A[:3,:3]).as_quat()]
        b['T_imu_cam'].append(dict(zip('px py pz qx qy qz qw'.split(),pose)))
        intr = dict(zip('fx fy cx cy k1 k2 k3 k4'.split(),[K[0,0],K[1,1],K[0,2],K[1,2],*c['D']]))
        b['intrinsics'].append(dict(camera_type='kb4', intrinsics=intr))
        shifts.append(float(c['timeshift_cam_imu_s']))
    cfg = json.loads((ROOT/'configs/nori/nori_vio_config.json').read_text())
    cfg['value0']['config.optical_flow_type'] = 'geometry_guided_stereo'
    cfg['value0']['config.optical_flow_detection_grid_size'] = grid
    (out/'calibration.json').write_text(json.dumps(dict(value0=b),allow_nan=False))
    (out/'config.json').write_text(json.dumps(cfg))
    return round(np.mean(shifts)*1e9)


def measurements(stream, cal, out, grid, counts):
    chunks, groups = {}, {}
    meta = None
    for code,p in frames(stream):
        if code == 143:
            if meta is not None:
                raise ValueError('One session per run')
            meta = json.loads(p)
            shift = prepare(meta, cal, out, grid)
            counts['shift_ns'] = shift
            scale = meta['imu_scale']
            continue
        if code == 142:
            tail = json.loads(p)
            if tail.get('failed') or not tail.get('drain_complete') or tail['session_id'] != meta['session_id']:
                raise ValueError('Incomplete source session')
            counts['source_discarded'] = tail.get('discarded_frames')
            return
        if code not in (129,144,145):
            continue
        if meta is None:
            raise ValueError('Missing LV2 session header')
        if code == 129:
            _,t,node,cs,*meas,mask,state = struct.unpack('<IQBBhhhhhhBB',p)
            if cs != 0 or node != 0:
                continue
            if mask != 63 or state != 2:
                counts['imu_rejected'] += 1
                continue
            yield t,1,struct.pack('<6d',*[x*scale['gyro_scale_rad_s_per_lsb'] for x in meas[3:]],
                                  *[x*scale['accel_scale_m_s2_per_lsb'] for x in meas[:3]])
        elif p[0] in (1,3):
            if code == 144:
                s,enc,_,seq,pts,n,j = struct.unpack_from('<BBHIQHH',p)
                if enc != 1 or j >= n:
                    raise ValueError('Expected JPEG chunks')
                item = chunks.setdefault((s,seq),[pts,n,[]])
                if item[:2] != [pts,n] or len(item[2]) != j:
                    raise ValueError('Invalid JPEG chunk order')
                item[2].append(p[20:])
                continue
            s,seq = struct.unpack_from('<II',p)
            ev = json.loads(p[8:])
            a = ev['cameras'][s]
            img = chunks.pop((s,seq),None)
            if (not ev['association_valid'] or not ev['within_center_limit'] or img is None
                    or img[0] != int(a['pts_ns']) or img[1] != len(img[2])
                    or a['camera_id'] != s or int(a['sequence']) != seq):
                counts['bad_images'] += 1
                continue
            g = int(ev['group_sequence'])
            pair = groups.setdefault(g,{})
            pair[s] = (int(a['center_monotonic_ns']),b''.join(img[2]))
            if len(pair) == 2:
                groups.pop(g)
                (t,left),(u,right) = pair[1],pair[3]
                if t == u:
                    yield t+shift,2,struct.pack('<II',len(left),len(right))+left+right
                else:
                    counts['unpaired'] += 2
            while len(groups)>16:
                groups.pop(min(groups))
                counts['unpaired'] += 1
            if len(chunks)>64:
                raise ValueError('Missing JPEG timing metadata')
    raise ValueError('Missing LV2 end record')

def run(a,stream):
    out = a.out.resolve()
    out.mkdir(exist_ok=False,parents=True)
    cal = json.loads(a.calibration.read_text())
    counts = dict(imu_rejected=0,bad_images=0,unpaired=0,imu=0,pairs=0,outside_imu=0)
    data = measurements(stream,cal,out,a.grid,counts)
    live = a.mode != 'offline'
    engine = ROOT/'tools'/('live_stereo_vio_v2/basalt_live_stereo_vio' if live else
                           'fresh_stereo_vio_v3/basalt_vio_fresh_stereo')
    if not engine.is_file():
        raise FileNotFoundError('Run bash build.sh first')
    mav = out/'dataset/mav0'
    if not live:
        for sub in ['imu0','cam0/data','cam1/data']:
            (mav/sub).mkdir(parents=True)
    cmd = [str(engine),'calibration.json','config.json']
    log = (out/'vio.log').open('w')
    proc = None
    imu,images,pending = [],[],[]
    start = None
    last = [0,0,0]
    def submit(t,kind,p):
        nonlocal start,proc
        if t <= last[kind]:
            raise ValueError('Nonmonotonic measurement')
        last[kind] = t
        if live:
            if proc is None:
                proc = subprocess.Popen(cmd,cwd=out,stdin=subprocess.PIPE,stdout=log,stderr=log)
            if a.mode == 'replay':
                if start is None:
                    start = time.monotonic()-t*1e-9
                time.sleep(max(0,start+t*1e-9-time.monotonic()))
            proc.stdin.write(struct.pack('<4sIqI',b'LVI1',kind,t,len(p))+p)
            proc.stdin.flush()
        elif kind == 1:
            imu.append([t,*struct.unpack('<6d',p)])
        else:
            n,_ = struct.unpack_from('<II',p)
            for i,buf in enumerate((p[8:8+n],p[8+n:])):
                im = cv2.imdecode(np.frombuffer(buf,np.uint8),cv2.IMREAD_GRAYSCALE)
                if im is None or im.shape!=(1024,1280):
                    raise ValueError('Unexpected image size')
                if not cv2.imwrite(str(mav/f'cam{i}/data/{t}.png'),im,[cv2.IMWRITE_PNG_COMPRESSION,1]):
                    raise OSError('Image write failed')
            images.append(t)
        counts['imu' if kind==1 else 'pairs'] += 1
    first = None
    try:
        for t,kind,p in data:
            if kind == 1:
                if first is None:
                    first = t
                submit(t,kind,p)
            elif first is None or t<first:
                counts['outside_imu'] += 1
            else:
                pending.append((t,kind,p))
            while pending and pending[0][0]<last[1]:
                submit(*pending.pop(0))
            if a.seconds and first and last[1]-first >= a.seconds*1e9:
                counts['partial_run'] = True
                break
        counts['outside_imu'] += len(pending)
        if counts['pairs']<2:
            raise ValueError('Not enough synchronized images')
        if live:
            proc.stdin.write(struct.pack('<4sIqI',b'LVI1',0,0,0))
            proc.stdin.close()
            if proc.wait(timeout=60):
                raise RuntimeError('Live engine failed; see vio.log')
            if not (out/'live_states.jsonl').stat().st_size:
                raise RuntimeError('No live poses')
        else:
            np.savetxt(mav/'imu0/data.csv',imu,fmt=['%.0f']+['%.16g']*6,delimiter=',',header='timestamp_ns,wx,wy,wz,ax,ay,az')
            for i in range(2):
                (mav/f'cam{i}/data.csv').write_text('#timestamp [ns],filename\n'+''.join(f'{t},{t}.png\n' for t in images))
            subprocess.run([str(engine),'--dataset-path',str(out/'dataset'),'--dataset-type','euroc',
                '--cam-calib','calibration.json','--config-path','config.json','--show-gui','0',
                '--use-imu','1','--use-double','1','--num-threads','4','--save-trajectory','euroc'],
                cwd=out,stdout=log,stderr=log,check=True)
    finally:
        if proc is not None and proc.poll() is None:
            proc.terminate()
            proc.wait()
        log.close()
        (out/'counts.json').write_text(json.dumps(counts,indent=2))
    print(out,counts)


class GrowingFile:
    """Wait for a complete LV2 field when the recorder is still writing."""
    def __init__(self, stream):
        self.stream = stream

    def read(self, n):
        data = bytearray()
        deadline = time.monotonic() + 30
        while len(data) < n:
            part = self.stream.read(n - len(data))
            if part:
                data.extend(part)
                deadline = time.monotonic() + 30
            elif time.monotonic() >= deadline:
                raise TimeoutError('No new LV2 bytes for 30 seconds before session end')
            else:
                time.sleep(.01)
        return bytes(data)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['offline','replay','live'])
    p.add_argument('--input',type=Path,help='LV2 binary; live reads stdin if omitted')
    p.add_argument('--calibration',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--seconds',type=float,help='limit to a prefix for local testing')
    p.add_argument('--grid',type=int,choices=[40,64])
    p.add_argument('--follow',action='store_true',help='live: follow a growing LV2 file')
    a=p.parse_args()
    if a.follow and (a.mode!='live' or not a.input):
        p.error('--follow requires live and --input')
    if a.grid is None:
        a.grid=40 if a.mode=='offline' else 64
    if a.input is None and a.mode!='live':
        p.error('--input required')
    if a.input:
        with a.input.open('rb') as stream:
            run(a,GrowingFile(stream) if a.follow else stream)
    else:
        run(a,sys.stdin.buffer)
