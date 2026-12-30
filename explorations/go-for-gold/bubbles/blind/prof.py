import cProfile,pstats,sys
sys.argv=['x','99','15']; cProfile.run(open('t4.py').read().replace("out{seed}","prof{seed}"),'p.dat'); pstats.Stats('p.dat').sort_stats('cumtime').print_stats(18)
