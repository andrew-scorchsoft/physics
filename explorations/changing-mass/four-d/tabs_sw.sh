cd /home/user/physics/explorations/changing-mass/four-d
for r in 1 4 8 16; do ml=$(python3 -c "print($r**-.25)"); python3 blur.py $ml 8 switch .05 > /tmp/claude-0/s/766337036446/scratchpad/fourd/avg_r${r}_T8_switch.txt; done
for T in 12 16 20; do python3 blur.py 1 $T switch .05 > /tmp/claude-0/s/766337036446/scratchpad/fourd/avg_r1_T${T}_switch.txt; done
