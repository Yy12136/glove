#!/usr/bin/python3
"""Build an isolated experimental Basalt frontend without rebuilding shared libs."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess

BASE = Path(__file__).resolve().parents[1]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=BASE/'tools/geometry_guided_vio_v1')
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    build=BASE/'basalt/build/relwithdebinfo'
    protected=[build/'basalt_vio',build/'libbasalt.so']
    before={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in protected}
    commands=json.loads((build/'compile_commands.json').read_text())
    sources=[(BASE/'basalt/src/vio.cpp',out/'vio.o','/src/vio.cpp'),
             (BASE/'nori_tools/src/geometry_guided_optical_flow.cpp',out/'geometry_guided_optical_flow.o','/src/optical_flow/optical_flow.cpp')]
    executed=[]
    for source,obj,template in sources:
        entry=next(x for x in commands if x['file'].endswith(template))
        command=shlex.split(entry['command'])
        command[command.index('-o')+1]=str(obj)
        command[command.index('-c')+1]=str(source)
        command=[x for x in command if x not in ('-g','-O3')]+['-O2','-g0']
        print('Compiling',source,flush=True)
        with (out/(obj.stem+'.build.log')).open('w') as log:
            result=subprocess.run(command,cwd=build,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode:raise RuntimeError('Compile failed: '+str(out/(obj.stem+'.build.log')))
        executed.append(command)
    link_line=subprocess.check_output(['ninja','-t','commands','basalt_vio'],cwd=build,text=True).splitlines()[-1]
    command=shlex.split(link_line.split('&&')[1])
    command[command.index('CMakeFiles/basalt_vio.dir/src/vio.cpp.o')]=str(out/'vio.o')
    command[command.index('-o')+1]=str(out/'basalt_vio_geometry_guided')
    command.insert(command.index('libbasalt.so'),str(out/'geometry_guided_optical_flow.o'))
    with (out/'link.log').open('w') as log:
        subprocess.run(command,cwd=build,stdout=log,stderr=subprocess.STDOUT,check=True)
    executed.append(command)
    after={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in protected}
    assert before==after,'Protected default engine/library changed'
    report={'commands':executed,'default_engine_and_library_sha256_unchanged':after,
            'source_sha256':{str(s):hashlib.sha256(s.read_bytes()).hexdigest() for s,_,_ in sources},
            'engine':str(out/'basalt_vio_geometry_guided'),
            'engine_sha256':hashlib.sha256((out/'basalt_vio_geometry_guided').read_bytes()).hexdigest()}
    (out/'build_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('BUILT',report['engine'],flush=True)

if __name__=='__main__':main()
