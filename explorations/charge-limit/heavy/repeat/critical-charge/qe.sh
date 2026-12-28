while kill -0 28824 2>/dev/null; do sleep 1; done
python3 g2.py fold_D6a_0.9912_r1.npz D6y 1.15 "[.99115]" "s0=-6.,s1=10." > D6y.log 2>&1
