while kill -0 20591 2>/dev/null; do sleep 1; done
python3 th.py s_D110m_000.npz D110f "dl=.5,lmin=1e-30,hs=.045,nc=54,nmax=1,rlag=1.5" > D110f.log 2>&1
python3 th.py s_D6m_000.npz D6f "dl=.5,lmin=1e-30,hs=.045,nc=54,nmax=1,rlag=1.5" > D6f.log 2>&1
