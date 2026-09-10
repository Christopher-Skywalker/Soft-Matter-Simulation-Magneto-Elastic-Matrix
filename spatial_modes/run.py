"""Record matched full-lattice trajectories without changing previous runs."""
import subprocess
import math
import json
import hashlib
from analyze import ROOT, BASE, CASES

def prepare(name,geom,data,extra):
    dest=ROOT/name; dest.mkdir(exist_ok=True)
    source=(BASE/geom/'in.lattice_fixed').read_text()
    # Keep all physical commands, replace only output and duration commands.
    lines=[l for l in source.splitlines() if not l.startswith(('dump ', 'dump_modify ', 'run '))]
    lines += ['variable movable atom gmask(g_mobile)',
        'write_dump all custom reference.dump id x y v_movable modify sort id format float %.12g',
        'run 62832',
        'dump spatial all custom 79 trajectory.dump id x y vx vy v_dx v_dy',
        'dump_modify spatial sort id format float %.10g',
        'run 31416', 'write_restart final.restart']
    (dest/'record.in').write_text('\n'.join(lines)+'\n')
    args={'data_file':str(BASE/geom/data),'Lambda':.1,'Omega':1,'dt':.002,
          'sample_every':16,'dump_every':3142, **extra}
    if geom=='elliptical':
        args.update({f'metrics_{k}_file':f'metrics_{k}.dat' for k in ['all','mobile','core']})
    else: args['metrics_file']='metrics_all.dat'
    command=['mpirun','-np','8','lmp_mpi','-in','record.in','-log','log.lammps']
    for k,v in args.items(): command+=['-var',k,str(v)]
    metadata={'command':command,'steps':94248,'dt':.002,'Lambda':.1,'Omega':1,
        'record_from_step':62832,'sample_steps':79,
        'source_sha256':hashlib.sha256(source.encode()).hexdigest(),
        'data_sha256':hashlib.sha256((BASE/geom/data).read_bytes()).hexdigest()}
    (dest/'protocol.json').write_text(json.dumps(metadata,indent=2))
    return dest,command

if __name__=='__main__':
    for name,(geom,data,extra) in CASES.items():
        dest,command=prepare(name,geom,data,extra)
        if (dest/'COMPLETED').exists(): continue
        print('RUNNING '+name,flush=True)
        with (dest/'stdout.txt').open('w') as f:
            subprocess.run(command,cwd=dest,stdout=f,stderr=subprocess.STDOUT,check=True)
        (dest/'COMPLETED').write_text('94248 steps completed\n')
        print('COMPLETED '+name,flush=True)
