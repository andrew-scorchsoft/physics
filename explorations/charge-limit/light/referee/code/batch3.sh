cd .
python3 code/em.py
echo == AdS gauge lowering q at a=9.5
python3 code/gauge.py ga_a9.5 q 1.0,0.9975,0.995,0.9925,0.99,0.988,0.986,0.984 52 150 .07 .02 gq95
echo == AdS gauge lowering q at a=9
python3 code/gauge.py ga_a9.2 a 9.2,9.1,9.0 52 150 .07 .02 gq
python3 code/gauge.py gq_a9.0 q 1.0,0.9975,0.995,0.9925,0.99,0.9875,0.985,0.9825,0.98,0.978,0.976 52 150 .07 .02 gq90
echo == AdS gauge a=8.5
python3 code/gauge.py mw_a8.5 q 1.0,0.9925,0.985,0.98,0.975,0.97,0.965,0.961,0.958,0.956 52 150 .07 .02 gq85
echo == AdS gauge a=10
python3 code/gauge.py gb_a10.0 q 1.0,0.9985,0.997,0.9955,0.994,0.9925,0.991,0.99 56 170 .06 .012 gq100
echo == large a
for s in "rw_a12.0 12.5,13" "lw_a13.0 13.5,14" "lw_a14.0 15,16" "lw_a16.0 17,18" "lw_a18.0 19,20"; do set -- $s; python3 code/up.py $1 lw $2 self; done
echo ALLDONE
