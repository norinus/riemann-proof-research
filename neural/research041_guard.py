"""Fail-closed ranking of premises; training smoke test uses synthetic data only."""
import json
import torch
from .model import ProofRanker, train_step


def eligible_mask(records):
    by_id = {r['id']: r for r in records}
    if len(by_id) != len(records):
        raise ValueError('duplicate node')
    memo, active = {}, set()

    def visit(key):
        if key in active or key not in by_id:
            raise ValueError('cycle or missing dependency')
        if key not in memo:
            active.add(key)
            r = by_id[key]
            deps = [visit(d) for d in r['depends']]
            memo[key] = r['status'] == 'verified' and all(deps)
            active.remove(key)
        return memo[key]

    return torch.tensor([visit(r['id']) for r in records], dtype=torch.bool)


def guarded_rank(scores, records):
    mask = eligible_mask(records).to(scores.device)
    if scores.ndim != 1 or len(scores) != len(records):
        raise ValueError('score shape')
    if not torch.isfinite(scores).all():
        raise ValueError('non-finite score')
    ids = torch.nonzero(mask, as_tuple=True)[0]
    return ids[torch.argsort(scores[ids], descending=True, stable=True)]


def smoke_test():
    torch.manual_seed(41)
    torch.set_num_threads(1)
    records = [
        {'id': 'a', 'status': 'verified', 'depends': []},
        {'id': 'b', 'status': 'draft', 'depends': ['a']},
        {'id': 'c', 'status': 'verified', 'depends': ['b']},
        {'id': 'd', 'status': 'verified', 'depends': ['a']},
    ]
    assert eligible_mask(records).tolist() == [True, False, False, True]
    assert guarded_rank(torch.tensor([0., 100., 99., 1.]), records).tolist() == [3, 0]
    for bad in ([{'id': 'x', 'status': 'draft', 'depends': ['x']}],
                [{'id': 'x', 'status': 'verified', 'depends': ['missing']}]):
        try:
            eligible_mask(bad)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid graph accepted')
    nodes = torch.randn(4, 8)
    edges = torch.tensor([[0, 1, 0], [1, 2, 3]])
    goal = torch.randn(8)
    model = ProofRanker(features=8, hidden=16)
    opt = torch.optim.Adam(model.parameters(), lr=0.01)
    labels = torch.tensor([0., 0., 0., 1.])
    before = [p.detach().clone() for p in model.parameters()]
    losses = [train_step(model, opt, nodes, edges, goal, labels) for _ in range(8)]
    assert any(not torch.equal(a, b) for a, b in zip(before, model.parameters()))
    with torch.no_grad():
        order = guarded_rank(model(nodes, edges, goal), records).tolist()
    assert set(order) == {0, 3}
    return {'torch': torch.__version__, 'optimizer_steps': 8,
            'loss_first': losses[0], 'loss_last': losses[-1],
            'eligible_rank': order, 'synthetic_only': True}


if __name__ == '__main__':
    print(json.dumps(smoke_test()))
