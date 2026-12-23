"""One run file: python gen.py NAME [key=value ...]  Written to runs/NAME.toml. The hole of the fault unless changed."""
import sys
d = dict(eps=.5, t=40, pos='0.03,0.03,0.03', spin='0.25,0.0,0.25', h0=2.0, pts=49, levels=5, frm=2, cp=33, courant=.25, eta=None, form=None, mass=.8, mom='0.0,0.0,0.0', keep=0, weight=None, horizon=2.0, common=None, lapse='pre-collapsed', solver=None)
for a in sys.argv[2:]:
    k, v = a.split('='); assert k in d, k
    d[k] = v
n = sys.argv[1]
o = lambda k, key: '' if d[k] is None else f'{key} = ' + (f'"{d[k]}"\n' if k in ('form', 'weight', 'solver') else f'{d[k]}\n')
print(f'''format = 3
[grid]
spacing = {float(d['h0'])}
points = {d['pts']}
levels = {d['levels']}
[grid.chains]
from = {d['frm']}
points = {d['cp']}
{o('common', 'common_points')}[initial_data]
kind = "punctures"
{o('solver', 'solver')}[[initial_data.puncture]]
mass = {d['mass']}
position = [{d['pos']}]
momentum = [{d['mom']}]
spin = [{d['spin']}]
[gauge]
initial = "{d['lapse']}"
{o('eta', 'eta')}[evolution]
t_end = {d['t']}
dissipation = {d['eps']}
courant = {d['courant']}
{o('form', 'formulation')}{o('weight', 'dissipation_shift_weight')}[checkpoint]
keep_last = {'true' if int(d['keep']) else 'false'}
[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "horizon"
every = {float(d['horizon'])}
puncture = 1
r0 = 0.6''', file=open(f'../runs/{n}.toml', 'w'))
