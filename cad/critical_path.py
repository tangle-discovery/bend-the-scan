"""Critical path of build.json, written back into it: start_h, finish_h, slack_h, critical. Also the same plan on one shift (8 h, 5 days)."""
import json, os
F = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'build.json')
def cpm(S, dur):
    ids = {s['id'] for s in S}; bad = [(s['id'], w) for s in S for w in s['waits_for'] if w not in ids]
    if bad: raise SystemExit('unknown predecessors: %s' % bad)
    D = {s['id']: s for s in S}; es, order, left = {}, [], list(D)
    while left:
        rdy = [i for i in left if all(w in es for w in D[i]['waits_for'])]
        if not rdy: raise SystemExit('cycle among %s' % left)
        for i in rdy: es[i] = max([es[w]+dur(D[w]) for w in D[i]['waits_for']] or [0]); order.append(i); left.remove(i)
    end = max(es[i]+dur(D[i]) for i in D); ls = {}
    for i in reversed(order):
        nx = [ls[j] for j in D if i in D[j]['waits_for']]; ls[i] = min(nx or [end])-dur(D[i])
    return es, ls, end
def main():
    J = json.load(open(F)); S = J['steps']; h = lambda s: s['hours']
    es, ls, end = cpm(S, h); one = lambda s: s['hours']*(168/40 if s['attended'] else 1)
    e1, l1, end1 = cpm(S, one)
    for s in S:
        i = s['id']; s['start_h'] = round(es[i], 1); s['finish_h'] = round(es[i]+h(s), 1); s['slack_h'] = round(ls[i]-es[i], 1); s['critical'] = s['slack_h'] < .05
        s['one_shift_start_day'] = round(e1[i]/24, 1); s['one_shift_critical'] = l1[i]-e1[i] < .05
    path = sorted([s for s in S if s['critical']], key=lambda s: s['start_h'])
    J['critical_path'] = [s['id'] for s in path]
    J['totals'] = dict(critical_path_h=round(end, 1), days_round_the_clock=round(end/24, 1), days_one_shift=round(end1/24), sum_of_all_steps_h=sum(map(h, S)), parallel_gain=round(sum(map(h, S))/end, 2), computed_by='cad/critical_path.py')
    json.dump(J, open(F, 'w'), indent=1, ensure_ascii=False); print(J['totals']); print(' > '.join(J['critical_path']))
if __name__ == '__main__': main()
