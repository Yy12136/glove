#!/usr/bin/python3
"""Build isolated fresh-stereo VIO; preserve existing VIO and VO binaries."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',type=Path,required=True)
    a=ap.parse_args();out=a.output.resolve()
    if (out/'basalt_vio_fresh_stereo').exists():raise ValueError('Refusing to overwrite a built engine')
    out.mkdir(parents=True,exist_ok=True)
    base=Path(__file__).resolve().parents[1];build=base/'basalt/build/relwithdebinfo'
    old=base/'tools/geometry_guided_vio_v1';source=base/'nori_tools/src/fresh_stereo_vio.cpp'
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    protected=[build/'basalt_vio',build/'libbasalt.so',old/'basalt_vio_geometry_guided']
    before={str(p):sha(p) for p in protected}
    entry=next(e for e in json.loads((build/'compile_commands.json').read_text()) if e['file'].endswith('/src/vi_estimator/sqrt_keypoint_vio.cpp'))
    command=shlex.split(entry['command']);command[command.index('-c')+1]=str(source);command[command.index('-o')+1]=str(out/'repair.o')
    command=[x for x in command if x not in ('-g','-O3')]+['-O2','-g0']
    with (out/'build.log').open('w') as f:result=subprocess.run(command,cwd=build,stdout=f,stderr=subprocess.STDOUT)
    if result.returncode:raise RuntimeError('Build failed: '+str(out/'build.log'))
    marg_source=source.with_name('fresh_stereo_vio_marg.cpp')
    marg_command=command.copy()
    marg_command[marg_command.index('-c')+1]=str(marg_source)
    marg_command[marg_command.index('-o')+1]=str(out/'marg.o')
    with (out/'marg_build.log').open('w') as f:
        subprocess.run(marg_command,cwd=build,stdout=f,stderr=subprocess.STDOUT,check=True)
    previous=json.loads((old/'build_report.json').read_text());link=previous['commands'][-1].copy()
    link[link.index('-o')+1]=str(out/'basalt_vio_fresh_stereo');link.insert(link.index('libbasalt.so'),str(out/'repair.o'))
    link.insert(link.index('libbasalt.so'),str(out/'marg.o'))
    link+=['-Wl,--export-dynamic']
    with (out/'link.log').open('w') as f:subprocess.run(link,cwd=build,stdout=f,stderr=subprocess.STDOUT,check=True)
    assert before=={str(p):sha(p) for p in protected}
    report={'engine':str(out/'basalt_vio_fresh_stereo'),'engine_sha256':sha(out/'basalt_vio_fresh_stereo'),
            'protected_original_binaries_unchanged':before,'compile_command':command,'link_command':link,
            'marginalization_compile_command':marg_command,
            'source_sha256':{str(p):sha(p) for p in [source,marg_source,source.with_name('fresh_stereo_vio_helpers.hpp'),source.with_name('fresh_stereo_vo_helpers.hpp')]},
            'implementation':'Specialization of Basalt double-precision VIO measure(); original inertial integration, covariance, velocity/bias joint optimizer, calibration and visual frontend preserved.'}
    (out/'build_report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
