while kill -0 29891 2>/dev/null; do sleep 1; done
cd ../x
python3 eig.py sol_F8r08_000.npz sol_F8r08_001.npz sol_F8r08_002.npz sol_F8r08_003.npz sol_F8r08_006.npz sol_F8r08_009.npz sol_F8r08_011.npz > eigF8.log 2>&1
python3 eig.py ../v/sol_E8_10025_000.npz > /dev/null 2>&1
