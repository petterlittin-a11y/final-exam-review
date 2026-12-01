"""Reproducible Monte Carlo experiments; no measured data are used.

Run: python simulate.py
Only NumPy is required. Outputs are written beside this script in data/.
"""
from pathlib import Path
import csv
import json
import math
import platform
import time
import numpy as np

BASE = Path(__file__).resolve().parent
DATA = BASE / 'data'
SEED = 20261116
RATIOS = [.2, .5, 1, 2, 5, 10, 20, 50, 100, 200]
TAUS = [.2, 1., 4.]
MODELS = ['gaussian', 'telegraph']


def csv_write(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def discrete_variance(n, delta, tau=1.):
    """Exact variance / sigma^2 for n equally weighted stationary samples."""
    k = np.arange(1, n, dtype=float)
    return float((n + 2 * np.sum((n - k) * np.exp(-k * delta / tau))) / n**2)


def continuous_variance(r):
    return float(2 * (r + math.expm1(-r)) / r**2)


def step(x, model, rng, a):
    if model == 'gaussian':
        return a * x + math.sqrt(1 - a*a) * rng.standard_normal(x.shape)
    # Exact transition parity probability, including any hidden even flips.
    return x * np.where(rng.random(x.shape) < (1 - a) / 2, -1., 1.)


def initial(model, rng, size):
    return (rng.standard_normal(size) if model == 'gaussian'
            else rng.choice(np.array([-1., 1.]), size=size))


def mse_stats(means):
    sq = means**2
    mse = float(sq.mean())
    se = float(sq.std(ddof=1) / math.sqrt(len(sq)))
    return dict(mean_bias=float(means.mean()), mse=mse, rmse=math.sqrt(mse),
                mc_se=se, mc_ci_low=max(0., mse - 1.96*se),
                mc_ci_high=mse + 1.96*se,
                prob_abs_le_point1=float(np.mean(np.abs(means) <= .1)))


def mean_experiment():
    rows, arrays = [], {}
    m = 10000
    for mi, model in enumerate(MODELS):
        for ti, tau in enumerate(TAUS):
            delta = tau / 50
            rng = np.random.default_rng(np.random.SeedSequence([SEED, 1, mi, ti]))
            x = initial(model, rng, m)
            total = np.zeros(m)
            checkpoints = {round(r * tau / delta): r for r in RATIOS}
            for n in range(1, max(checkpoints)+1):
                x = step(x, model, rng, math.exp(-delta/tau))
                total += x
                if n in checkpoints:
                    r = checkpoints[n]
                    means = total/n
                    key = f'{model}_tau{tau:g}_r{r:g}'
                    arrays[key] = means.copy()
                    row = dict(model=model, tau_s=tau, delta_s=delta, ratio=r,
                               T_s=n*delta, N=n, M=m)
                    row.update(mse_stats(means))
                    row['theory_discrete'] = discrete_variance(n, delta, tau)
                    row['theory_continuous'] = continuous_variance(r)
                    row['rel_error_percent'] = 100*(row['mse']/row['theory_discrete']-1)
                    row['mc_z'] = ((row['mse']-row['theory_discrete'])/row['mc_se']
                                   if row['mc_se'] else 0.)
                    rows.append(row)
            print(f'mean experiment finished: {model}, tau={tau}', flush=True)
    csv_write(DATA/'mean_summary.csv', rows)
    np.savez_compressed(DATA/'mean_samples.npz', **arrays)
    return rows


def generate_paths(model, m, n, delta, tau, rng):
    paths = np.empty((m, n))
    x = initial(model, rng, m)
    a = math.exp(-delta/tau)
    for k in range(n):
        x = step(x, model, rng, a)
        paths[:, k] = x
    return paths


def first_crossing_estimates(paths, delta):
    """Within-record centering; overlap-corrected ACF; first 1/e crossing.

    Maximum lag is floor(N/2). No crossing and zero variance remain invalid,
    rather than being silently replaced with zero or the maximum lag.
    """
    m, n = paths.shape
    kmax = n//2
    centered = paths - paths.mean(axis=1, keepdims=True)
    nfft = 1 << (2*n-1).bit_length()
    ft = np.fft.rfft(centered, n=nfft, axis=1)
    acov = np.fft.irfft(ft*ft.conj(), n=nfft, axis=1)[:, :kmax+1]
    acov /= (n-np.arange(kmax+1))[None, :]
    c0 = acov[:, 0]
    nonzero = c0 > 1e-12
    rho = acov / np.where(nonzero, c0, 1)[:, None]
    cross = rho[:, 1:] <= math.exp(-1)
    hascross = np.any(cross, axis=1) & nonzero
    estimates = np.full(m, np.nan)
    idx = np.flatnonzero(hascross)
    k = np.argmax(cross[idx], axis=1)+1
    y0, y1 = rho[idx, k-1], rho[idx, k]
    estimates[idx] = delta*(k-1+(y0-math.exp(-1))/(y0-y1))
    statuses = np.full(m, 'no_crossing', dtype='U16')
    statuses[~nonzero] = 'zero_variance'
    statuses[hascross] = 'valid'
    return estimates, statuses


def correlation_experiment():
    rows, raw, acf_rows, paths_saved = [], [], [], {}
    m, tau, delta = 2000, 1., .05
    ratios = [2, 5, 10, 20, 50, 100, 200]
    for mi, model in enumerate(MODELS):
        rng = np.random.default_rng(np.random.SeedSequence([SEED, 2, mi]))
        allpaths = generate_paths(model, m, 4000, delta, tau, rng)
        paths_saved[model] = allpaths[:4].copy()
        for r in ratios:
            n = round(r/delta)
            estimates, statuses = first_crossing_estimates(allpaths[:, :n], delta)
            valid = estimates[np.isfinite(estimates)]
            q10, med, q90 = np.quantile(valid, [.1, .5, .9])
            row = dict(model=model, ratio=r, T_s=r, N=n, M=m,
                       valid_count=len(valid), valid_percent=100*len(valid)/m,
                       zero_variance_count=int(np.sum(statuses=='zero_variance')),
                       no_crossing_count=int(np.sum(statuses=='no_crossing')),
                       median_tau_s=float(med), q10_tau_s=float(q10),
                       q90_tau_s=float(q90), median_relative_bias_percent=100*(med/tau-1),
                       conditional_rmse_s=float(np.sqrt(np.mean((valid-tau)**2))))
            rows.append(row)
            for j, (est, status) in enumerate(zip(estimates, statuses)):
                raw.append(dict(model=model, ratio=r, repetition=j,
                                tau_hat_s=float(est) if np.isfinite(est) else '', status=status))
        # Known ensemble mean 0 and variance 1 are used only for model checking.
        n=allpaths.shape[1]
        nfft=1 << (2*n-1).bit_length()
        ft=np.fft.rfft(allpaths,n=nfft,axis=1)
        sums=np.fft.irfft(ft*ft.conj(),n=nfft,axis=1)[:, :101]
        pooled=(sums/(n-np.arange(101))[None,:]).mean(axis=0)
        for k, value in enumerate(pooled):
            acf_rows.append(dict(model=model, lag_s=k*delta, theory=math.exp(-k*delta),
                                 empirical_known_mean=float(value)))
        print(f'correlation experiment finished: {model}', flush=True)
    csv_write(DATA/'tau_summary.csv', rows)
    csv_write(DATA/'tau_estimates.csv', raw)
    csv_write(DATA/'acf_validation.csv', acf_rows)
    np.savez_compressed(DATA/'example_paths.npz', delta=delta, **paths_saved)
    return rows


def sampling_experiment():
    rows=[]
    m,tau,T,base_delta=10000,1.,20.,.01
    deltas=[5.,2.,1.,.5,.2,.1,.05,.02,.01]
    intervals=[round(d/base_delta) for d in deltas]
    for mi,model in enumerate(MODELS):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,3,mi]))
        x=initial(model,rng,m)
        sums=np.zeros((len(deltas),m))
        for k in range(1,round(T/base_delta)+1):
            x=step(x,model,rng,math.exp(-base_delta/tau))
            for j,every in enumerate(intervals):
                if k%every==0:sums[j]+=x
        for j,delta in enumerate(deltas):
            n=round(T/delta)
            row=dict(model=model,T_s=T,tau_s=tau,delta_s=delta,N=n,M=m)
            row.update(mse_stats(sums[j]/n))
            row['theory_discrete']=discrete_variance(n,delta,tau)
            row['theory_continuous']=continuous_variance(T/tau)
            rows.append(row)
        print(f'sampling experiment finished: {model}',flush=True)
    csv_write(DATA/'sampling_summary.csv',rows)
    return rows


def self_checks():
    # The FFT estimator must agree with direct lag products on a small fixture.
    x=np.array([[1.,3.,-2.,4.,0.,2.]])
    z=x-x.mean(axis=1,keepdims=True)
    ft=np.fft.rfft(z,n=16,axis=1)
    actual=np.fft.irfft(ft*ft.conj(),n=16,axis=1)[0,:4]/(6-np.arange(4))
    expected=np.array([np.mean(z[0,:6-k]*z[0,k:]) for k in range(4)])
    assert np.allclose(actual,expected)
    assert abs(discrete_variance(1,.02)-1)<1e-12
    for r in RATIOS:
        vd=discrete_variance(round(r/.02),.02)
        vc=continuous_variance(r)
        assert abs(vd/vc-1)<.001,'Discretization is not adequately controlled'
    # For both stationary recursions E[X(k+1)X(k)] = a sigma^2.
    a=math.exp(-.02)
    assert abs((1-2*((1-a)/2))-a)<1e-14
    assert abs((a*a+(1-a*a))-1)<1e-14


def main():
    t0=time.perf_counter()
    DATA.mkdir(parents=True,exist_ok=True)
    self_checks()
    mean_rows=mean_experiment()
    tau_rows=correlation_experiment()
    sampling_rows=sampling_experiment()
    metadata=dict(seed=SEED,python=platform.python_version(),numpy=np.__version__,
                  mean_M=10000,tau_M=2000,sampling_M=10000,taus_s=TAUS,
                  ratios=RATIOS,mean_delta_over_tau=.02,tau_estimator_delta_s=.05,
                  time_window='T=N*delta; X0 is stationary, sample X1 through XN',
                  ci='MSE +/- 1.96 * sample SD(squared sample means) / sqrt(M)',
                  max_mse_relative_error_percent=max(abs(x['rel_error_percent']) for x in mean_rows),
                  max_discretization_relative_error_percent=max(100*abs(x['theory_discrete']/x['theory_continuous']-1) for x in mean_rows),
                  max_abs_mse_mc_z=max(abs(x['mc_z']) for x in mean_rows),
                  elapsed_seconds=time.perf_counter()-t0,
                  output_rows=dict(mean=len(mean_rows),tau=len(tau_rows),sampling=len(sampling_rows)))
    (DATA/'metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(metadata,ensure_ascii=False,indent=2),flush=True)


if __name__=='__main__':main()
