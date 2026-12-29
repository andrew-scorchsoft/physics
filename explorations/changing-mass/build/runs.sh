# all runs in results.out. Build: g++ -O3 -march=native -ffast-math -std=c++17 sim.cpp -o sim2; cp sim2 sim3
# main table: steps and slow variation
for t in 10 20 40 60 80; do n=400; [ $t -ge 40 ] && n=200; [ $t -ge 60 ] && n=100; ./sim2 step $t 1 $n 11 CRX 0.25 1 0.3 0; done
for t in 10 20 40 60; do n=400; [ $t -ge 40 ] && n=200; [ $t -ge 60 ] && n=100; ./sim2 step $t 1 $n 12 CRX 0.5 2 0.3 0.4; done
for t in 10 20 40 60; do n=400; [ $t -ge 40 ] && n=200; [ $t -ge 60 ] && n=100; ./sim2 flip $t 1 $n 13 CRX 0.25 1 0.5 ; done
for t in 10 20 40 60; do n=400; [ $t -ge 40 ] && n=200; [ $t -ge 60 ] && n=100; ./sim2 flip $t 1 $n 14 CRX 1 0.25 0.5 ; done
# rough space-filling backgrounds: does X grow? does R?
for q in 1 2; do for t in 6 10 15 20 25 30 35; do n=1000; [ $t -ge 15 ] && n=300;  [ $t -ge 25 ] && n=100; ./sim2 cosx $t 1 $n 21 CRX 1 0.8 $q; done; done
for t in 10 20 40 60 80 100; do ./sim2 cosx $t 1 $((t<50?300:60)) 22 CR 1 0.8 2; done
# from the order alone, against the same rule with true left and right
for t in 6 10 20 ; do ./sim3 step $t 1 $((t<15?2000:300)) 31 R 0.25 1 0.3 0; ./sim3 step $t 1 $((t<15?2000:300)) 31 RM 0.25 1 0.3 0 1; done
./sim3 step 30 1 60 31 RM 0.25 1 0.3 0 1; ./sim3 step 40 1 30 31 RM 0.25 1 0.3 0 1
# density: same physics, closer points
for r in 1 4 16; do ./sim3 step 10 $r 1000 32 CRMX 0.25 1 0.3 0; ./sim3 slope 10 $r 1000 32 CRM 0.6 0.6 0.5; ./sim3 costx 10 $r 1000 32 CR 1 0.5 0.5; done
# monotone slow change, long
for t in 10 20 40 60 80; do ./sim3 slope $t 1 $((t<50?200:60)) 33 CRM 0.6 0.6 0.2; done
for t in 10 20 30; do ./sim3 slope $t 1 100 33 X 0.6 0.6 0.2; done
# moving interval
for v in 0 0.6 0.9 0.97; do for t in 10 20 40; do ./sim3 bcos $t 1 $((t<30?200:100)) 34 CR 1 0.5 0.3 $v; done; ./sim3 bcos 20 1 100 34 X 1 0.5 0.3 $v; done
# strong step
for b in 2 4; do for t in 5 10 20 30 40; do ./sim3 step $t 1 $((t<30?1000:200)) 35 CRMX 0.25 $b 0.3 0; done; done
# rough labels against the floor, and exactness at short times
for d in 0.5 1; do for t in 6 10; do ./sim3 iid $t 1 4000 1 CXRU 1 $d; done; ./sim3 iid 20 1 400 1 CXRU 1 $d; ./sim3 iid 30 1 60 1 CXRU 1 $d; done
./sim3 step 4 1 1000000 2 X 0.5 2 0.7 0; ./sim3 step 6 1 1000000 3 X 0.5 2 0.7 0; ./sim3 cosx 6 1 300000 3 X 1 0.6 1.5 0; ./sim3 flip 6 1 1000000 3 XU 0.3 1.5 0.4 0
# second program: python3 check2.py A; B; C 20 200; C 40 60. Third: python3 check3.py
