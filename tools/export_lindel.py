import pickle, json, numpy as np, os
SRC = '../vendor/Lindel'
OUT = '../model'

w = pickle.load(open(os.path.join(SRC,'Model_weights.pkl'),'rb'))
label, rev_index, features, frame_shift = pickle.load(open(os.path.join(SRC,'model_prereq.pkl'),'rb'))

w1,b1,w2,b2,w3,b3 = [np.asarray(x, dtype=np.float32) for x in w]

# sanity: rev_index is exact inverse of label
assert len(label) == len(rev_index) == 557
for i,k in rev_index.items():
    assert label[k] == i, (i,k)

buf = np.concatenate([w1.ravel(), b1.ravel(), w2.ravel(), b2.ravel(), w3.ravel(), b3.ravel()]).astype(np.float16)
buf.tofile(os.path.join(OUT,'lindel_weights.f16.bin'))
print('weights bytes', buf.nbytes, 'elems', buf.size)

prereq = {
    'revIndex': [rev_index[i] for i in range(557)],
    'features': features,                      # 2649 entries, mh-key -> col idx
    'frameShift': [int(x) for x in np.asarray(frame_shift).ravel()],
    'shapes': {'w1':[384,2],'b1':[2],'w2':[3033,536],'b2':[536],'w3':[104,21],'b3':[21]},
}
with open(os.path.join(OUT,'lindel_prereq.json'),'w') as f:
    json.dump(prereq, f, separators=(',',':'))
print('prereq bytes', os.path.getsize(os.path.join(OUT,'lindel_prereq.json')))
print('n features', len(features), 'max feat idx', max(features.values()))
