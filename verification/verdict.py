"""Common ending of every independent check: print each required condition with its value, then one line
VERDICT: PASS or VERDICT: FAIL, and exit with status 0 or 1. verify_all.sh accepts a check only if the exit
status is 0 and the line VERDICT: PASS is printed, so that no required condition can be skipped silently."""
import sys
def conclude(conditions):
    ok = True
    print('REQUIRED CONDITIONS:')
    for name, value in conditions:
        print(f'  {name} = {value}')
        ok = ok and (value is True)
    print('VERDICT:', 'PASS' if ok else 'FAIL', flush=True)
    sys.exit(0 if ok else 1)
