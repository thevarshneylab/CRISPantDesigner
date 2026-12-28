import sys, os, json, pickle, random
sys.path.insert(0, '/tmp/claude-0/s/510626000040/scratchpad/lindel_dl/Lindel-master')
import numpy as np
from Lindel.Predictor import gen_prediction
SRC='/tmp/claude-0/s/510626000040/scratchpad/lindel_dl/Lindel-master/Lindel'
wb=pickle.load(open(os.path.join(SRC,'Model_weights.pkl'),'rb'))
prereq=pickle.load(open(os.path.join(SRC,'model_prereq.pkl'),'rb'))
rev_index=prereq[1]

random.seed(7)
seqs=[]
# from bundled examples
p='/tmp/claude-0/s/510626000040/scratchpad/lindel_dl/Lindel-master/example_sequences.txt'
for line in open(p):
    s=line.strip().split('\t')[0].upper()
    if len(s)>=60 and set(s[:60])<=set('ACGT') and s[33:36] in ('AGG','TGG','CGG','GGG'):
        seqs.append(s[:60])
print('from file:', len(seqs))
# random sequences with enforced PAM
while len(seqs) < 60:
    s=[random.choice('ACGT') for _ in range(60)]
    s[33]=random.choice('ATCG'); s[34]='G'; s[35]='G'
    seqs.append(''.join(s))

out=[]
for s in seqs:
    y,fs = gen_prediction(s, wb, prereq)
    y=np.asarray(y).ravel()
    top=sorted(((float(y[i]), rev_index[i]) for i in range(len(y)) if y[i]!=0), reverse=True)[:8]
    out.append({'seq':s,'fs':float(fs),'yhat_sum':float(y.sum()),
                'top':[{'cls':c,'f':round(f,8)} for f,c in top]})
json.dump(out, open('/tmp/claude-0/s/510626000040/scratchpad/ref_predictions.json','w'), indent=1)
print('wrote', len(out), 'refs; example fs:', [round(o['fs'],4) for o in out[:6]])
