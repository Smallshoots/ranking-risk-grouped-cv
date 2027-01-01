"""Optional reconstruction of the supplied fold scores from local UCI archives.

Requires Python 3.12 and the packages listed in requirements.txt.
Each option selects a local input. No network or file writes.
"""
import argparse
import csv
from collections import defaultdict
import hashlib
import io
from itertools import combinations
import os
from pathlib import Path
import platform
import warnings
from zipfile import ZipFile
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
import scipy
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from threadpoolctl import threadpool_limits

if not __debug__:
    raise RuntimeError("Run without -O")
HERE = Path(__file__).resolve().parent
SEED = 20261227


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def features(a):
    x = np.column_stack((a,np.linalg.norm(a,axis=1)))
    center = x-x.mean(axis=0)
    unit = center[:,:3]/np.maximum(np.linalg.norm(center[:,:3],axis=0),1e-30)
    q = np.quantile(x,[.25,.50,.75],axis=0)
    power = np.square(np.abs(np.fft.rfft(center,axis=0)[1:]))
    norm = power.sum(axis=0)
    p = power/np.maximum(1e-60,norm)
    freq = np.where(norm<1e-60,0,(1+power.argmax(axis=0))/len(x))
    entropy = -np.sum(p*np.log(np.maximum(1e-60,p)),axis=0)/np.log(len(p))
    values = np.stack((x.mean(0),x.std(0),x.min(0),x.max(0),q[1],q[2]-q[0],
                       np.mean(np.abs(np.diff(x,axis=0)),axis=0),freq,entropy),axis=1)
    return np.concatenate((values.ravel(),(unit.T@unit)[np.triu_indices(3,k=1)]))


def evenly(seq,count):
    return [seq[i] for i in np.rint(np.linspace(0,len(seq)-1,count)).astype(int)]


def hhar(archive):
    assert sha(archive)=='8c9f8dd5f50074feaad2c5cec5d927a4fc8366324de26079629a3de3aef0e124'
    dev=[b'nexus4_1',b'nexus4_2',b's3_1',b's3_2']
    ids=[bytes([i]) for i in range(97,106)]
    acts=b'bike sit stand walk stairsup stairsdown'.split()
    last={}
    buf=defaultdict(list)
    cells=defaultdict(list)
    with ZipFile(archive) as outer, outer.open('Activity recognition exp.zip') as nested, \
         ZipFile(nested) as inner, inner.open('Activity recognition exp/Phones_accelerometer.csv') as csvfile:
        next(csvfile)
        for line in csvfile:
            row=line.rstrip().split(b',')
            if row[8] not in dev:
                continue
            who=(row[8],row[6])
            t=int(row[2])
            if who in last and not 0<t-last[who]<=10**9:
                buf[who].clear()
            last[who]=t
            buf[who].append((row[9],row[3:6]))
            if len(buf[who])!=512:
                continue
            segment=buf.pop(who)
            label=segment[0][0]
            if label not in acts or any(l!=label for l,_ in segment):
                continue
            raw=np.array([xyz for _,xyz in segment],dtype=float)
            if np.isfinite(raw).all():
                cells[who,label].append(features(raw) if who[0]==dev[-1] else None)
    mins=[min(len(cells[(d,i),a]) for i in ids for a in acts) for d in dev]
    assert max(mins[:3])<10 and mins[3]==27
    x=np.stack([v for i in ids for a in acts for v in evenly(cells[(dev[-1],i),a],27)])
    y=np.tile(np.repeat(np.arange(6),27),9)
    group=np.repeat(np.arange(9),162)
    assert x.shape == (1458,39) and np.isfinite(x).all()
    print('UCI 344 valid cell minima', mins, 'selected shape',x.shape,flush=True)
    return x,y,group


def har(archive):
    assert sha(archive)=='c00b803081a5c797cd5e4b83700a9810b38d53d9d84e01917e090e1fdbc81031'
    # Strict whitelist. No reads of test members or test-derived observations.
    with ZipFile(archive) as outer:
        bundle=io.BytesIO(outer.read('UCI HAR Dataset.zip')) if 'UCI HAR Dataset.zip' in outer.namelist() else archive
        with ZipFile(bundle) as z:
            def load_train(name):
                with z.open('UCI HAR Dataset/train/'+name+'_train.txt') as f:
                    return np.loadtxt(f)
            ids=load_train('subject').astype(int)
            labels=load_train('y').astype(int)
            arr=np.stack([load_train('Inertial Signals/total_acc_'+axis) for axis in 'xyz'],axis=-1)
    cells=[]
    for i in sorted(set(ids)):
        indices=np.where(ids==i)[0][::2]
        for a in range(1,7):
            cells.append(indices[labels[indices]==a])
    assert len(cells)==126 and min(map(len,cells))==18
    keep=np.array([i for cell in cells for i in evenly(cell,18)])
    x=np.stack([features(arr[i]) for i in keep])
    assert x.shape == (2268,39) and np.isfinite(x).all()
    print('UCI 240 training partition, selected shape',x.shape,flush=True)
    return x,labels[keep],np.unique(ids[keep],return_inverse=True)[1]


def compare(n,x,y,person):
    expected=HERE/f'activity_{n}.csv'
    with expected.open(encoding='ascii') as f:
        ref=list(csv.DictReader(f))
    assert len(ref)==len(list(combinations(range(n),3)))
    warnings.filterwarnings('error',category=ConvergenceWarning)
    warnings.filterwarnings('ignore',message="'C' was deprecated.*",category=FutureWarning)
    checked=0
    for row,inds in zip(ref,combinations(range(n),3)):
        assert tuple(int(row[k]) for k in 'ijk')==inds
        mask=np.isin(person,inds)
        assert int(mask.sum())==int(row['records'])
        scaler=StandardScaler()
        train=scaler.fit_transform(x[~mask])
        test=scaler.transform(x[mask])
        lr=LogisticRegression(C=1,max_iter=3000,tol=1e-6,solver='lbfgs',random_state=SEED)
        knn=KNeighborsClassifier(algorithm='brute',n_neighbors=5,n_jobs=1,weights='uniform')
        models = [('logistic',lr), ('five_nn',knn)]
        if n == 9:
            one = KNeighborsClassifier(algorithm='brute',n_neighbors=1,n_jobs=1,weights='uniform')
            svm = SVC(C=10,kernel='rbf',gamma='scale',random_state=SEED)
            models = [('one_nn',one),('five_nn',knn),('logistic',lr),('svm',svm)]
        for key,model in models:
            preds=model.fit(train,y[~mask]).predict(test)
            got=int((preds==y[mask]).sum())
            assert got==int(row[key]),(n,inds,key,got,row[key])
            checked+=1
        if checked%600==0:
            print(n,checked,'fits checked',flush=True)
    print('Verified from raw signals:',n,checked,'integer scores',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--uci344", type=Path, help="Original UCI archive, 9 participants and four classifiers")
    parser.add_argument("--uci240", type=Path, help="Original UCI archive, 21 training participants and two classifiers")
    args = parser.parse_args()
    if args.uci344 is None and args.uci240 is None:
        parser.error("Specify at least one input archive.")
    print("Python, NumPy, SciPy, scikit-learn", platform.python_version(),
          np.__version__, scipy.__version__, sklearn.__version__)
    with threadpool_limits(limits=1):
        if args.uci344 is not None:
            compare(9,*hhar(args.uci344))
        if args.uci240 is not None:
            compare(21,*har(args.uci240))


if __name__ == "__main__":
    main()
