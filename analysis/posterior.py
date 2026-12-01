"""Exact scalar posterior for a frozen mash Gaussian-mixture prior.

This exports sign/magnitude evidence; it does not estimate a new prior or FDR.
Latent coordinates retain exact zero-variance components without cancellation.
"""
import numpy as np
import pandas as pd
from scipy.special import ndtr, logsumexp

HOURS = [0, 3, 6, 12, 24]
LATE = np.array([-1., 0., 0., .5, .5])

def scalar_posterior(z, library, model, delta=np.log2(1.5), contrast=LATE):
    prior = library[(library.model == model) & (library.weight > 0)]
    if prior.empty: raise ValueError(f'No fitted prior: {model}')
    b = z[[f'b_{t}' for t in HOURS]].to_numpy(float)
    s = z[[f'se_{t}' for t in HOURS]].to_numpy(float)
    if not (np.isfinite(b).all() and np.isfinite(s).all() and (s > 0).all()):
        raise ValueError('Non-finite estimates or non-positive SE passed to posterior')
    logs, means, variances = [], [], []
    for row in prior.itertuples(index=False):
        U = np.array([getattr(row, f'u{i}') for i in range(1, 26)]).reshape(5, 5)
        val, vec = np.linalg.eigh((U+U.T)/2)
        if val.min() < -1e-9*max(1, val.max()): raise ValueError('Prior covariance not PSD')
        keep = val > max(val.max()*1e-12, 0.)
        L = vec[:, keep]*np.sqrt(np.maximum(val[keep], 0))
        C = np.broadcast_to(U, (len(z), 5, 5)).copy()
        C[:, np.arange(5), np.arange(5)] += s*s
        sign, logdet = np.linalg.slogdet(C)
        if not np.all(sign == 1): raise ValueError('Likelihood covariance not positive definite')
        solved = np.linalg.solve(C, b[..., None])[..., 0]
        logs.append(np.log(row.weight)-.5*(5*np.log(2*np.pi)+logdet+(b*solved).sum(1)))
        if not L.shape[1]:
            means.append(np.zeros(len(z))); variances.append(np.zeros(len(z))); continue
        M = contrast@L
        M[np.abs(M) < 1e-12*max(1, np.abs(L).max())] = 0
        LS = L[None, :, :]/s[:, :, None]
        H = np.eye(L.shape[1])[None, :, :]+np.einsum('nri,nrj->nij', LS, LS)
        inv = np.linalg.inv(H)
        rhs = np.einsum('nri,nr->ni', LS, b/s)
        means.append(np.einsum('i,nij,nj->n', M, inv, rhs))
        variances.append(np.maximum(0, np.einsum('i,nij,j->n', M, inv, M)))
    logw = np.column_stack(logs)
    w = np.exp(logw-logsumexp(logw, axis=1)[:, None])
    mu, var = np.column_stack(means), np.column_stack(variances)
    sd = np.sqrt(var); continuous = var > 0
    def probability(x, upper=False):
        values = ((mu > x) if upper else (mu < x)).astype(float)
        np.divide(mu-x if upper else x-mu, sd, out=values, where=continuous)
        values[continuous] = ndtr(values[continuous])
        return (w*values).sum(1)
    mean = (w*mu).sum(1)
    result = pd.DataFrame({'gene': z.gene.to_numpy(),
        'posterior_mean': mean,
        'posterior_SD': np.sqrt(np.maximum(0, (w*(var+mu*mu)).sum(1)-mean*mean)),
        'p_negative': probability(0), 'p_positive': probability(0, True),
        'p_negative_margin': probability(-delta), 'p_positive_margin': probability(delta, True),
        'raw_effect': b@contrast, 'raw_SE': np.sqrt(s*s@(contrast*contrast))})
    result['p_zero'] = np.maximum(0, 1-result.p_negative-result.p_positive)
    result['lfsr'] = 1-result[['p_negative', 'p_positive']].max(axis=1)
    result['direction'] = np.select([result.p_negative > result.p_positive+1e-12,
        result.p_positive > result.p_negative+1e-12], ['negative', 'positive'], default='none')
    result['sign_supported'] = result.lfsr <= .05
    return result

EVENTS = ['both_positive', 'both_negative', 'dof_positive_psr1_negative', 'dof_negative_psr1_positive']

def pair_probabilities(z, prefix=''):
    x = z.copy()
    for event, ds, ps in zip(EVENTS, ['positive', 'negative', 'positive', 'negative'],
                            ['positive', 'negative', 'negative', 'positive']):
        x[prefix+event] = x['dof_p_'+ds]*x['psr1_p_'+ps]
        x[prefix+event+'_margin'] = x['dof_p_'+ds+'_margin']*x['psr1_p_'+ps+'_margin']
    cols = [prefix+e for e in EVENTS]; mc = [c+'_margin' for c in cols]
    x[prefix+'max_quadrant'] = x[cols].max(axis=1, skipna=False)
    x[prefix+'max_margin_quadrant'] = x[mc].max(axis=1, skipna=False)
    x[prefix+'class'] = 'unresolved'
    for e in EVENTS: x.loc[x[prefix+e] > .95, prefix+'class'] = e
    both = (x.dof_lfsr <= .05) & (x.psr1_lfsr <= .05)
    pending = x[prefix+'class'].eq('unresolved')
    x.loc[pending & both, prefix+'class'] = 'both_marginals_only'
    x.loc[pending & (x.dof_lfsr <= .05) & ~(x.psr1_lfsr <= .05), prefix+'class'] = 'dof_side_supported_psr1_unresolved'
    x.loc[pending & (x.psr1_lfsr <= .05) & ~(x.dof_lfsr <= .05), prefix+'class'] = 'psr1_side_supported_dof_unresolved'
    x.loc[x[cols].isna().any(axis=1), prefix+'class'] = 'unavailable'
    return x
