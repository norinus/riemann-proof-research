"""Goal-interaction ranker experiment; heuristic only, no proof certification."""
import hashlib
import json
from pathlib import Path
import re
import torch
from torch import nn
from neural.model import ProofRanker, train_step


class InteractionRanker(ProofRanker):
    def __init__(self, hidden=32):
        super().__init__(hidden=hidden)
        self.score = nn.Sequential(nn.Linear(2*hidden, hidden), nn.ReLU(), nn.Linear(hidden, 1))


def vector(claim):
    v=torch.zeros(64)
    for token in re.findall(r'[a-z0-9]+',claim.lower()):
        i=int.from_bytes(hashlib.sha256(token.encode()).digest()[:4],'big')%64
        v[i]+=1
    return v/v.norm().clamp_min(1)


def audit(nodes):
    seen={}
    for n in nodes:
        assert n['id'] not in seen and set(n['deps']) <= seen.keys()
        if n['status']!='open':
            assert all(seen[d]!='open' for d in n['deps'])
        seen[n['id']]=n['status']


def sample(nodes, goal_id):
    i=next(i for i,n in enumerate(nodes) if n['id']==goal_id)
    goal=nodes[i]
    pool=[n for n in nodes[:i] if n['status']!='open']
    ids={n['id']:j for j,n in enumerate(pool)}
    assert set(goal['deps']) <= ids.keys()
    pairs=[(ids[d],ids[n['id']]) for n in pool for d in n['deps'] if d in ids]
    edges=torch.tensor(pairs,dtype=torch.long).reshape(-1,2).T.contiguous()
    labels=torch.tensor([int(n['id'] in goal['deps']) for n in pool])
    return torch.stack([vector(n['claim']) for n in pool]),edges,vector(goal['claim']),labels


def train(cls, samples, held):
    torch.manual_seed(29)
    model=cls(hidden=32)
    opt=torch.optim.Adam(model.parameters(),lr=.01)
    def loss():
        with torch.no_grad():
            return sum(nn.functional.binary_cross_entropy_with_logits(model(x,e,g),y.float()).item() for x,e,g,y in samples)/len(samples)
    before=loss()
    for _ in range(40):
        for args in samples:
            train_step(model,opt,*args)
    after=loss()
    x,e,g,y=held
    with torch.no_grad():
        rank=model(x,e,g).argsort(descending=True)
        k=int(y.sum())
        hits=int(y[rank[:k]].sum())
        # Fixed graph, two different goal vectors; remove common logit offset.
        a=model(x,e,g)
        b=model(x,e,vector('unrelated harmonic totient goal'))
        delta=((a-a.mean())-(b-b.mean())).abs().max().item()
    return dict(loss_before=before,loss_after=after,hits=hits,k=k,centered_logit_change=delta)


def run():
    path=Path(__file__).resolve().parents[1]/'data/research029-dependencies.json'
    data=json.loads(path.read_text())
    nodes=data['nodes']
    audit(nodes)
    index={n['id']:i for i,n in enumerate(nodes)}
    assert all(index[g]<index[data['holdout_goal']] for g in data['train_goals'])
    samples=[sample(nodes,g) for g in data['train_goals']]
    held=sample(nodes,data['holdout_goal'])
    torch.set_num_threads(1)
    torch.use_deterministic_algorithms(True)
    old=train(ProofRanker,samples,held)
    new=train(InteractionRanker,samples,held)
    assert old['centered_logit_change'] < 1e-5
    assert new['centered_logit_change'] > 1e-5
    return dict(nodes=len(nodes),training_goals=len(samples),steps_per_model=40*len(samples),old=old,new=new,torch=str(torch.__version__))


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True))
