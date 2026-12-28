cd "$(dirname "$0")"
for q in 0.558 0.5582 ; do echo q $q; ./strip $q 1.5 1.95 7; done
for q in 0.5842 0.5844 0.5846 0.5848; do echo -n "$q: "; for s in 1.25 1.32 1.4 1.5 1.65; do echo -n "$s[$(./trans $q $s 1.1 1.9 3000|awk '{printf "%s ",$1}')] "; done; echo; done
for q in 0.605 0.61 0.615; do echo -n "$q: "; for s in 2.1 2.3 2.5 2.7 3 3.5; do echo -n "$s[$(./trans $q $s 1.5 40 8000|awk '{printf "%s ",$1}')] "; done; echo; done
for q in 0.3 0.5 0.54 0.565 0.583; do ./walk $q 0.3 0.9 1.4 1 25 0.1 1e-12 1e-7 > ../out/green_$q.txt; done
./walk 0.585 0.1 1.0 1.3 1 300 0.1 1e-12 3e-9 > ../out/main_0.585.txt
read a b < <(./trans 0.59 3 1 30 40000 | awk '$1=="->0"{print $2*0.999,$3*1.001}'); ./walk 0.59 3 $a $b 1 30 0.1 1e-12 1e-7 > ../out/detup_0.59.txt; ./walk 0.59 3 $a $b -1 70 0.08 1e-12 1e-8 > ../out/detdn_0.59.txt
read a b < <(NODE=1 ./trans 0.58 2 2.5 9 4000 | awk '$1=="0>-"{print $2*0.999,$3*1.001}'); echo node $a $b; NODE=1 ./walk 0.58 2 $a $b -1 60 0.08 1e-11 1e-7 > ../out/onenode_a.txt
read a b < <(NODE=1 ./trans 0.58 1.2277 1.0 2.0 20000 | awk '$1=="->0"{print $2*0.99999,$3*1.00001}'); echo node2 $a $b
for s in 0.898 0.935 1.071 1.308 1.488 1.643 0.848; do echo "s0=$s $(NODE=1 ./trans 0.58 $s 1.05 3 60000 | tr '\n' ' ' | cut -c1-250)"; done
