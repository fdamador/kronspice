"""Checks on the finished files: frames per scene from the mp4, streams, loudness, audio/video sync."""
import os, re, subprocess, sys
sys.argv = ["check"]; import video as v, numpy as np
from concurrent.futures import ThreadPoolExecutor
ff = v.ff(); os.makedirs("check", exist_ok=True); [os.remove("check/" + f) for f in os.listdir("check")]
def grab(a):
    i, k, f = a; t = (v.F0[i] + f * (v.F0[i + 1] - v.F0[i])) / 30
    subprocess.run([ff, "-y", "-loglevel", "error", "-ss", f"{t:.3f}", "-i", "flux_squeeze.mp4", "-frames:v", "1", f"check/s{i + 1:02d}_{k}.png"], check=True)
with ThreadPoolExecutor(6) as e: list(e.map(grab, [(i, k, f) for i in range(11) for k, f in enumerate((.22, .58, .93))]))
def info(*a): return subprocess.run([ff, "-hide_banner", *a, "-f", "null", "-"], capture_output=True, text=True, encoding="utf-8").stderr
for f in ("flux_squeeze.mp4", "flux_squeeze_no_voice.mp4", "narration_ai_voice.mp3"):
    s = info("-i", f); print("\n" + f, round(os.path.getsize(f) / 1e6, 1), "MB"); print("\n".join(l.strip() for l in s.splitlines() if re.search(r"Duration|Stream #0.*(Video|Audio)|frame=", l))[:900])
    if f.endswith("mp4"): b = open(f, "rb").read(); print("faststart", b.find(b"moov") < b.find(b"mdat"))
s = info("-i", "flux_squeeze.mp4", "-af", "ebur128=peak=true"); print(re.findall(r"I:\s+(\S+) LUFS", s)[-1], "LUFS, true peak", re.findall(r"Peak:\s+(\S+) dBFS", s)[-1])
def pcm(f): return np.frombuffer(subprocess.run([ff, "-loglevel", "error", "-i", f, "-vn", "-ac", "1", "-ar", "8000", "-f", "f32le", "-"], capture_output=True).stdout, np.float32)
a = pcm("flux_squeeze.mp4"); worst = 0
for i, (n, _) in enumerate(v.SCENES):   # find each scene's own wav in the finished file
    w = pcm(f"audio/{i + 1:02d}_{n}.wav")[:16000]; t0 = v.F0[i] / 30 + v.LEAD; k = int((t0 - .5) * 8000); lo = max(0, k); seg = a[lo:k + 8000 + len(w)]
    d = (lo + np.argmax(np.correlate(seg, w, "valid"))) / 8000 - t0; worst = max(worst, abs(d)); print(f"{n} {d * 1000:+.0f} ms", end="  ")
print("\nworst sync error", round(worst * 1000, 1), "ms")
