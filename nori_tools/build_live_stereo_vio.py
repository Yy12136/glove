#!/usr/bin/python3
"""Compile a streaming-only main; preserve/reuse tested full-VIO v3 objects."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess

BASE=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    build=BASE/'basalt/build/relwithdebinfo'
    prior=json.loads((BASE/'tools/fresh_stereo_vio_v3/build_report.json').read_text())
    source=BASE/'nori_tools/src/live_stereo_vio.cpp'
    entry=next(e for e in json.loads((build/'compile_commands.json').read_text()) if e['file'].endswith('/src/vio.cpp'))
    command=shlex.split(entry['command'])
    command[command.index('-c')+1]=str(source)
    command[command.index('-o')+1]=str(out/'main.o')
    command=[v for v in command if v not in ('-g','-O3')]+['-O2','-g0']
    with (out/'build.log').open('x') as log:
        subprocess.run(command,cwd=build,stdout=log,stderr=subprocess.STDOUT,check=True)
    link=prior['link_command'].copy()
    link[link.index(str(BASE/'tools/geometry_guided_vio_v1/vio.o'))]=str(out/'main.o')
    link[link.index('-o')+1]=str(out/'basalt_live_stereo_vio')
    with (out/'link.log').open('x') as log:
        subprocess.run(link,cwd=build,stdout=log,stderr=subprocess.STDOUT,check=True)
    report=dict(source=str(source),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        engine=str(out/'basalt_live_stereo_vio'),compile_command=command,link_command=link,
        estimator_mathematics_changed=False,uses_imu=True,uses_wrist_vio=False,
        prior_build_report=str(BASE/'tools/fresh_stereo_vio_v3/build_report.json'))
    (out/'build_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['engine'])

if __name__=='__main__':main()
