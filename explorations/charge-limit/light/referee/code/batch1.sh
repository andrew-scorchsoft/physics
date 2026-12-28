cd .
G="48 120 0,.1 .765,.05"
python3 code/up.py rw_a9.5 rw 9.6,9.7,9.8,9.9 same
python3 code/up.py rw_a9.5 rw 9.4 same
for s in "8.5 mw_a8.5 0.985,0.975,0.968,0.964 0.001" "9.0 m0 0.99,0.985,0.98 0.001" "9.5 rw_a9.5 0.99,0.986 0.0008" "9.7 rw_a9.7 0.99,0.986 0.0008" "9.8 rw_a9.8 0.99,0.986 0.0008" "9.9 rw_a9.9 0.99,0.986 0.0008" "12.0 rw_a12.0 0.99,0.98,0.97 0.0015"; do set -- $s
python3 code/line.py $2 B$1 $3 self | tail -1; l=${3##*,}
python3 code/t4.py B$1_q$l b$1 $G | tail -1
python3 code/pt.py B$1_q$l b$1 $l $1 $G B$1_q$l
python3 code/qdown.py b$1 fo$1 self $4 1.5e5 22 | grep -v "^  cut" | tail -7
done
echo ALLDONE
