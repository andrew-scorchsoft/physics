"""Both public code paths, refinements and cross-method tolerances."""
import match
import radial
import second
import shooting


def check():
    first = match.run()
    other = second.run()
    radial.controls()
    for args, case in zip(radial.cases, match.CASES, strict=True):
        assert tuple(map(float, case)) == args
        target = first[60, case]
        hi = radial.solve(*args, 3e-13, 45)
        lo = radial.solve(*args, 2e-11, 32)
        for values in (hi, lo):
            assert abs(values[0]-float(target['kappa'])) < 1e-8
            keys = [(5, 'lifted', .005)] if args[2] == 1 else [(1, 'Y', 1e-7), (3, 'D', .005)]
            for i, name, tolerance in keys:
                err = abs(values[i]/float(target[name])-1)
                print('ground relative differences', case, name, err)
                assert err < tolerance and abs(hi[i]/lo[i]-1) < tolerance
    for args, case, values in zip(shooting.CASES, second.CASES, shooting.run(), strict=True):
        assert tuple(map(float, case)) == args
        for val, key in zip(values, ('ratio', 'Q2')):
            err = abs(val/float(other[60, case][key])-1)
            print('second relative differences', case, key, err)
            assert err < .005
    print('All numerical comparisons passed')


if __name__ == '__main__':
    check()
