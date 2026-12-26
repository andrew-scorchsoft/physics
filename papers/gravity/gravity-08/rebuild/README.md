# A second version of the main check

An AI agent wrote this from [STATEMENT.md](STATEMENT.md) without using the first program. It uses the [CAPD library](https://github.com/CAPDGroup/CAPD) (version 6.1.0), which isn't included.

| Cap | Limit checked | Result |
| --- | --- | --- |
| 1/3 | 0.27074 | 33,061 tiles, none failed, full coverage (`cover.out`) |
| 1 | 0.35405 | 106,343 tiles, none failed, full coverage (`cover.out`) |
| The 16 caps from 0.35 to 0.93 | The upper values in the paper's Table 1 | None failed, full coverage. See `results/`, where "ALL OK" means every tile passed and nothing was left uncovered |

It checks the hypothesis of Proposition 3. It doesn't check the step from there to stars, or the exact limit in Section 4. The weakest part is the code written around CAPD: we only compared it with ordinary calculations at a few points.

## Run it

Build CAPD, then:

```bash
g++ prove6.cpp $(capd-config --cflags) -O3 -o prove6 $(capd-config --libs)
./run_cap.sh 0.6
```

One cap takes up to an hour on one core. `prove5.cpp` is an earlier version, used for 0.4 and part of 0.6. `prove2.cpp`, `prove3.cpp` and `prove4.cpp` were used for caps of 1/3 and 1, with `cover.py`. We changed one thing in CAPD: its `filib` part now throws an error on division by zero instead of stopping the program. That only affects tiles that fail and get split.
