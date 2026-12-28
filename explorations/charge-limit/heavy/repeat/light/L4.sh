while pgrep -f "ref.py" >/dev/null; do sleep 1; done
cd ../d; python3 conv.py ../l/sol_A10m_q0.985.npz ../l/d_A10_0.985.npz 40 .06 > ../l/d985.log 2>&1
