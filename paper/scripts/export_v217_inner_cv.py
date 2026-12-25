import sys, json
sys.path.insert(0,'scripts'); sys.argv=['x']
import mech_score_v217 as M
from pathlib import Path
B=M.B; DOC=M.DOC
tl=json.loads((DOC/'task_list_v217_a1.json').read_text()); meta={k['task']:k for k in tl['kept']}
print('task,best_simple,max5')
for t in meta:
    try:
        S=[B.score(t,r) for r in M.ROWS]; b=B.score(t,'best_simple'); print(f'{t},{b:.6f},{max(S):.6f}')
    except Exception as e: pass
