import sys, json, time, os
sys.path.insert(0, '.')
import endpoints as E
m = int(sys.argv[1]); idx = json.load(open(sys.argv[2])); tag = sys.argv[3]
graphs = json.load(open(f'survivors{m}.json'))
with open(f'sub{m}_{tag}.jsonl', 'a') as out:
    for i in idx:
        t = time.time()
        try:
            st, cs, leaves = E.solve(m, graphs[i], node_limit=200000)
            rec = {'i': i, 'stats': dict(st), 'circles': dict(cs), 'survivors': leaves[:3], 'sec': round(time.time()-t, 1)}
        except RuntimeError as e:
            rec = {'i': i, 'error': str(e), 'sec': round(time.time()-t, 1)}
        out.write(json.dumps(rec) + '\n'); out.flush()
