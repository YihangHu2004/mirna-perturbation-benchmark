"""Exact expanded-data Spearman, with fixed sorting and tie membership."""
import numpy as np

class RankPlan:
    def __init__(self, values):
        values = np.asarray(values)
        self.order = np.argsort(values, kind='stable')
        ordered = values[self.order]
        self.starts = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1]
        self.group = np.cumsum(np.r_[True, ordered[1:] != ordered[:-1]]) - 1
        self.inverse = np.argsort(self.order)

    def ranks(self, weights):
        ordered = weights[:, self.order]
        totals = np.add.reduceat(ordered, self.starts, axis=1)
        midranks = np.cumsum(totals, axis=1) - (totals - 1) / 2
        return midranks[:, self.group][:, self.inverse]

class SpearmanPlan:
    def __init__(self, scores, phenotype):
        self.x = [RankPlan(x) for x in np.asarray(scores)]
        self.y = RankPlan(phenotype)

    def evaluate(self, weights):
        w = np.atleast_2d(weights).astype(np.float64)
        total = w.sum(axis=1)
        y = self.y.ranks(w)
        y -= (w * y).sum(axis=1)[:, None] / total[:, None]
        vy = (w * y * y).sum(axis=1)
        result = []
        for plan in self.x:
            x = plan.ranks(w)
            x -= (w * x).sum(axis=1)[:, None] / total[:, None]
            with np.errstate(invalid='ignore', divide='ignore'):
                result.append((w * x * y).sum(axis=1) /
                              np.sqrt((w * x * x).sum(axis=1) * vy))
        return np.array(result).T
