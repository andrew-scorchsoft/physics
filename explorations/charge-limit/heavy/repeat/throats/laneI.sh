cd ../x
python3 eig.py ../v/sol_G8_000.npz ../v/sol_G8_001.npz ../v/sol_G8_002.npz ../v/sol_G8_003.npz > eigG8.log 2>&1
python3 eig.py sol_F8r08_000.npz sol_F8r08_001.npz sol_F8r08_002.npz sol_F8r08_006.npz sol_F8r08_011.npz > eigF8.log 2>&1
cd ../d
python3 qm.py s_J102_000.npz 8 1.01,1.005,1.003,1.0 Q8b > Q8b.log 2>&1
