"""Independent frequency-domain and beat timing checks, no external recordings."""
from pathlib import Path
import json
import numpy as np


def designs():
    # Prewarp the band edges. Evaluate the transfer functions without MATLAB.
    w = lambda f: np.tan(np.pi * f)
    t4 = lambda x: 8*x**4 - 8*x**2 + 1
    eps = lambda db: 10**(db/10)-1
    loss = lambda x: 10*np.log10(1+x)
    h = w(.30)/w(.20)
    l = w(.20)/w(.30)
    a, b = w(.20), w(.30)
    mapped = [abs((w(f)**2-a*b)/(w(f)*(b-a))) for f in (.15,.35)]
    return np.array([[4,.75,loss(eps(.75)*t4(h)**2)],
                     [4,loss(eps(28)/t4(1/l)**2),28],
                     [16,1,loss(eps(1)*min(mapped)**16)]])


def spectrum(samples, fs):
    x = np.asarray(samples)
    if x.ndim != 1 or not np.isrealobj(x) or x.size < 2 or not np.isfinite(x).all() or fs <= 0:
        raise ValueError("invalid samples")
    mag = np.abs(np.fft.rfft(x-x.mean()))/len(x)
    mag[1:None if len(x)%2 else -1] *= 2
    return np.fft.rfftfreq(len(x), 1/fs), mag


def envelope(x, fs):
    x = np.asarray(x)
    if x.ndim != 1 or x.size < fs or not np.isfinite(x).all() or fs < 40:
        raise ValueError("invalid waveform")
    if np.max(np.abs(x.imag)) > 1e-10 * max(1, np.max(np.abs(x.real))):
        raise ValueError("unexpected complex signal")
    power = np.abs(np.diff(x, prepend=x[0])*fs)**2
    width = round(.04*fs)
    return np.convolve(power, np.ones(width)/width, mode="same")


def beat_indices(x, fs):
    # Synthetic oracle: local maxima of derivative energy, then align to raw peaks.
    e = envelope(x, fs)
    peaks = np.flatnonzero((e[1:-1] > e[:-2]) & (e[1:-1] >= e[2:]) &
                           (e[1:-1] > .35*e.max())) + 1
    indices = []
    for k in peaks:
        start = max(0,k-round(.1*fs))
        i = start + np.argmax(np.abs(x[start:k+round(.1*fs)]))
        if not indices or i-indices[-1] >= .25*fs:
            indices.append(i)
    return np.array(indices, dtype=int)


def synthetic(fs=256):
    t = np.arange(32*fs)/fs
    return np.exp(-.5*((t%1-.5)/.018)**2) + .08*np.sin(2*np.pi*50*t)+.1*np.sin(np.pi*t)


def audit():
    ref = json.loads(Path(__file__).with_name("data").joinpath("designs.json").read_text())
    np.testing.assert_allclose(designs(), ref, atol=1e-6, rtol=0)
    r = beat_indices(synthetic(),256)
    np.testing.assert_allclose(r, np.arange(128,8192,256),atol=3)
    return {"stopband_dB":designs()[:,2].round(6).tolist(), "beats":len(r),
            "mean_RR_s":float(np.diff(r).mean()/256)}


if __name__ == "__main__":
    print(json.dumps(audit(),indent=2))
