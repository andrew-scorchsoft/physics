cd .
while ! grep -q ALLDONE state/batch2.out 2>/dev/null; do sleep 2; done
echo == fixed q=0.985: path in a
python3 code/up.py L10b p985 9.8,9.6,9.4,9.2,9.0 self
python3 code/up.py p985_a9.0 p985 8.8,8.6,8.4,8.2,8.0 self
python3 code/up.py p985_a8.0 p985 7.6,7.2,6.8,6.5,6.4 self
python3 code/up.py L10b p985 10.25,10.5,10.75,11 self
python3 code/up.py p985_a11.0 p985 11.5,12 self
python3 code/up.py p985_a12.0 p985 12.5,13 self
python3 code/up.py p985_a13.0 p985 13.5,14 self
python3 code/up.py p985_a14.0 p985 15,16 self
python3 code/up.py p985_a16.0 p985 17,18 self
echo ALLDONE
