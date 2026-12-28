f=$1; q=$2; t=$3; sk=${4:-8}
grep -v '#' ../out/$f.txt | tail -60 | awk -v k=$sk 'NR%k==0{print $1,$2}' > ../out/s_$f; timeout $t ./deep $q ../out/s_$f 1e-13 160 1e-13 > ../out/deep_$f.txt
echo "=== $f"; python3 bkt.py $q ../out/$f.txt ../out/deep_$f.txt; grep -v '#' ../out/deep_$f.txt | tail -1
