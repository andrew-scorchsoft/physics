"""Build conditional cluster and bright-galaxy force proxies at published warp-target positions."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import tarfile

import h5py
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

LARGE = 2238.4850808296887    # present scalar range of chi0=64 M example, physical Mpc
GC = 4.30091727e-9/3.085677581491367e19   # km s^-2 Mpc^2 per solar mass
HASH = {'catalogue':'3a8f8334a804ac0f9cf08d0443ba34b0abf39df53ec50c8a07b11c01f06df2ce',
        'signals':'056fbb128efade3b2ed0029777a619f3880b8afa51a09fa7fbadc0206bc46885',
        'measurement':'dcd84543675b85a4b86407d0e8005dcff70568290a96b4ac4c7baedd7b06d1f4'}


def record(root, name, member):
    path=root/f'dfw_{name}.tar.gz'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == HASH[name]
    with tarfile.open(path) as f:
        return io.BytesIO(f.extractfile(member).read())


def vectors(ra,dec):
    a,d=np.deg2rad([ra,dec])
    los=np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],axis=1)
    east=np.stack([-np.sin(a),np.cos(a),np.zeros_like(a)],axis=1)
    north=np.cross(los,east)
    return los,east,north


def targets(root):
    haloes=np.load(record(root,'catalogue','catalogue/warp_halos.npy'))
    sig=np.loadtxt(record(root,'signals','signals/Signals_warp_NoScreen_19.dat'))
    with np.load(record(root,'measurement','measurement/new_w1.npz')) as n:
        keep=n['ok_r']&(n['npix_med_r']>=3)&np.isfinite(n['w1_mf_r'])&np.isfinite(n['S2_mf_fid']) & n['size_ok']
    keep[[6,1222,1875,3036,4163,4208,4318]]=False
    assert keep.sum()==3968 and np.allclose(haloes[:,2],sig[:,1],rtol=3e-5)
    ra,dec,r,_,_,phi=haloes[keep,:6].T
    los,east,north=vectors(ra,dec)
    ang=np.deg2rad(phi-90.)
    normal=north*np.cos(ang[:,None])+east*np.sin(ang[:,None])
    assert np.allclose(np.einsum('ij,ij->i',los,normal),0,atol=1e-14)
    # Projection aligns with published w1 sign after multiplication by -1.
    weights=sig[keep,3:18]
    ref=np.sum(np.where(weights>0,weights*sig[keep,18:33],0),axis=1)
    return np.flatnonzero(keep),los*r[:,None],normal,ref


def cluster_fields(file, xyz):
    assert hashlib.sha256(file.read_bytes()).hexdigest()=='7f6181781b48c629abc126d9feb58f75a70dbb0608de93d1c36bc18a93defd67'
    members=[]
    with h5py.File(file) as f:
        for i in np.flatnonzero(f['summary/in_fiducial'][:]):
            g=f[f'posterior/association_{i}']
            pos=g['positions'][:].astype(float)-np.asarray(f.attrs['original_observer_coords'])
            m=g['masses'][:];r=g['SO_200_crit_SORadius'][:]
            ids=g['realization_ids'][:].astype(int)
            check=vectors(g['ra'][:],g['dec'][:])[0]*g['dist'][:][:,None]
            assert np.max(np.abs(pos-check))<.001
            members.append(np.column_stack([ids,pos,m,r]))
    all_halo=np.vstack(members)
    configs={'8Mpc_400':(8,400),'20Mpc_400':(20,400),'long_150':(LARGE,150),'long_200':(LARGE,200),
             'long_300':(LARGE,300),'long_400':(LARGE,400),'Newton_400':(np.inf,400)}
    fields={name:np.zeros((80,len(xyz),3),np.float64) for name in configs}
    dist_to_radius=np.full(len(xyz),1e10);counts=[]
    for j in range(80):
        m=all_halo[:,0]==j
        pos=all_halo[m,1:4];mass=all_halo[m,4];radius=all_halo[m,5];rr=np.linalg.norm(pos,axis=1)
        counts.append(len(pos))
        for lo in range(0,len(xyz),256):
            block=slice(lo,lo+256)
            diff=pos[None,:,:]-xyz[block,None,:]
            d=np.maximum(1e-8,np.linalg.norm(diff,axis=2))
            dist_to_radius[block]=np.minimum(dist_to_radius[block],(d/radius).min(axis=1))
            for key,(l,rmax) in configs.items():
                # Screen finite range with full Yukawa kernel. No truncation or halo softening;
                # report comparisons only where targets are exterior to 2R200 for every source.
                q=d/l;weight=GC*mass*(rr<rmax)*(1+q)*np.exp(-q)/d**3
                fields[key][j,block]=np.einsum('ts,tsj->tj',weight,diff)
    return fields,dist_to_radius,counts


def observed_tracers(file,xyz,hubble=70,abs_cut=-24.6,inner_radius=2.):
    # Remove VizieR timestamped metadata, keep the table from its column names onwards.
    lines=file.read_text().splitlines()
    start=next(i for i,s in enumerate(lines) if s.startswith('recno\t'))
    payload=[lines[start]]+[s for s in lines[start+3:] if s.strip()]
    body='\n'.join(payload)+'\n'
    assert hashlib.sha256(body.encode()).hexdigest()=='11ae7e4d94374a20ca2a2481001d884395a4669e22acac720cc2b62b79b5ebdb'
    reader=csv.DictReader(io.StringIO(body),delimiter='\t')
    rows=[]
    for row in reader:
        if row['Ref'].strip()=='zoa' or int(row['Cln'])!=0:
            continue
        d=float(row['Vcmb'])/hubble
        if 0<d<160:
            mag=float(row['Ksmag']);absmag=mag-5*np.log10(d)-25
            if mag<=11.5 and absmag<=abs_cut:
                rows.append([float(row['_RA']),float(row['_DE']),d,10**(-.4*(absmag+24.6))])
    ra,dec,r,lum=np.array(rows).T
    pos=vectors(ra,dec)[0]*r[:,None]
    tree=cKDTree(pos);near=tree.query_ball_point(xyz,32.)
    fields=np.zeros((2,len(xyz),3)); nn=np.zeros(len(xyz),int)
    for i,ng in enumerate(near):
        raw=pos[ng]-xyz[i]; ds=np.linalg.norm(raw,axis=1)
        incl=ds>=inner_radius   # exclude self and poorly determined near neighbours
        raw=raw[incl];ds=ds[incl];nn[i]=len(ds)
        v=raw*((1+ds/8)*np.exp(-ds/8)/ds**3)[:,None]
        fields[0,i]=v.sum(axis=0);fields[1,i]=lum[np.asarray(ng,int)[incl]]@v
    return fields,nn,dict(total_rows=len(payload)-1,source_count=len(lum),payload_sha256=hashlib.sha256(body.encode()).hexdigest())


def comparison(a,b,normal,keep):
    dot=np.einsum('ij,ij->i',a,b)
    denom=np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1)
    valid=keep & (denom>0)
    angle=np.rad2deg(np.arccos(np.clip(dot[valid]/denom[valid],-1,1)))
    proj=lambda arr:np.einsum('ij,ij->i',arr,normal)[valid]
    return dict(n=int(valid.sum()),angle_percentiles_deg=np.percentile(angle,[16,50,84]).tolist(),
                projected_sign_agreement=float(np.mean(np.sign(proj(a))==np.sign(proj(b)))),
                projected_spearman=float(spearmanr(proj(a),proj(b)).statistic),
                median_magnitude_ratio_b_over_a=float(np.median(np.linalg.norm(b[valid],axis=1)/np.linalg.norm(a[valid],axis=1))))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('warp_dir',type=Path);p.add_argument('manticore',type=Path);p.add_argument('twompp',type=Path)
    a=p.parse_args()
    rows,xyz,normal,ref=targets(a.warp_dir);r=np.linalg.norm(xyz,axis=1);los=xyz/r[:,None]
    c,outside,counts=cluster_fields(a.manticore,xyz)
    mean={k:v.mean(axis=0) for k,v in c.items()}
    trac,nn,meta=observed_tracers(a.twompp,xyz)
    # A full 32 Mpc source ball remains inside radial completeness limit and clear
    # of a deliberately generous |b| < 10 degree Galactic mask.
    b=np.abs(np.arcsin(np.clip(los@np.array([-.867666149,-.198076373,.455983776]),-1,1)))
    local=(r<128)&(r*np.sin(b-np.deg2rad(10))>32)&(outside>2)
    inner=(r<150)&(outside>2)
    both=local & (nn>0)
    meta.update(dict(targets=len(rows),targets_exterior=int((outside>2).sum()),targets_inner=int(inner.sum()),
                     targets_tracer_window=int(local.sum()),targets_nonempty_tracer_field=int(both.sum()),
                     clustered_sources_per_realisation=[int(min(counts)),float(np.median(counts)),int(max(counts))]))
    comp={}
    for a,b in [('8Mpc_400','20Mpc_400'),('8Mpc_400','long_400'),('long_150','long_400'),('long_200','long_400'),('long_300','long_400'),('long_400','Newton_400')]:
        comp[a+'__'+b]=comparison(mean[a],mean[b],normal,inner)
    comp['count_weight__light_weight']=comparison(trac[0],trac[1],normal,both)
    comp['bright_light__cluster_8Mpc']=comparison(trac[1],mean['8Mpc_400'],normal,both)
    # Distinct units; amplitudes of these two proxies cannot be compared.
    comp['bright_light__cluster_8Mpc'].pop('median_magnitude_ratio_b_over_a')
    for name,vec,sel in [('cluster_8Mpc',mean['8Mpc_400'],inner),('cluster_long',mean['long_400'],inner),('bright_light',trac[1],both)]:
        proj=-np.einsum('ij,ij->i',vec,normal)
        comp[name+'__published_warp_template']=dict(n=int(sel.sum()),projected_sign_agreement=float(np.mean(np.sign(proj[sel])==np.sign(ref[sel]))),projected_spearman=float(spearmanr(proj[sel],ref[sel]).statistic))
    for name in ['8Mpc_400','long_400']:
        each=c[name];refv=mean[name];dot=np.einsum('sij,ij->si',each,refv)
        den=np.linalg.norm(each,axis=2)*np.linalg.norm(refv,axis=1)
        ang=np.rad2deg(np.arccos(np.clip(dot/np.maximum(den,1e-100),-1,1)))
        comp[name+'_realisation_scatter']=np.percentile(np.median(ang[:,inner],axis=0),[16,50,84]).tolist()
    out=Path(__file__).resolve().parent
    (out/'diagnostics.json').write_text(json.dumps(dict(metadata=meta,comparisons=comp),indent=2)+'\n')
    # These are proxy vectors, separate contributions which can overlap. Do not add.
    np.savez_compressed(out/'environmental_proxies.npz',signal_row=rows,xyz_mpc=xyz,disk_normal=normal,
                         min_cluster_r_over_r200=outside,tracer_window=local,neighbour_count=nn,
                         bright_K=trac[1],bright_equal=trac[0],**mean)
    print(json.dumps(dict(metadata=meta,comparisons=comp),indent=2))
if __name__=='__main__': main()
