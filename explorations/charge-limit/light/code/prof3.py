import sys; sys.path.insert(0,'lib'); import ctypes,numpy as np,time,glob
fs=glob.glob('lib/**/libmkl_rt*',recursive=True)+glob.glob('/usr/local/lib/libmkl_rt*'); print(fs)
