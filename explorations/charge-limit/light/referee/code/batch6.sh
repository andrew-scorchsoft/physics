cd .
while ! grep -q ALLDONE state/gad.out; do sleep 2; done
sed -i 's/^    step=.*//' code/paper.py
python3 code/paper.py 40 140 0.001 9,9.5,10 900
sed -i "s/^g.setref(v)//" code/em.py
python3 code/em2.py
echo ALLDONE
