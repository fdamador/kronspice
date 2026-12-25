"""Kokoro narration: one wav per scene, plus caption line start times (audio/timing.json).
  python tts.py [voice]      record the scenes (default am_puck)
  python tts.py samples      scenes 1 and 4 in four voices, to voice_samples/
Line times: the quietest spot near the character-proportional estimate, then the next word's onset."""
import json, os, subprocess, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
import numpy as np, soundfile as sf
from kokoro_onnx import Kokoro
from narration import SCENES
LANG, SPEED = "en-us", 1.12
FIX = {"Kronspice": ("kɹˈɑːnspɪs", "kɹˈɑːnspˌaɪs"), "Los Alamos": ("ˈæləmˌoʊz", "ˈæləmˌoʊs")}
k = Kokoro("models/kokoro-v1.0.onnx", "models/voices-v1.0.bin")
def say(txt, voice):
    ph = k.tokenizer.phonemize(txt, lang=LANG)
    for w, (a, b) in FIX.items():
        if w in txt:
            assert a in ph, (w, ph); ph = ph.replace(a, b); assert b in ph and a not in ph; print(f"   fixed {w}: {a} -> {b}")
    a, sr = k.create(ph, voice=voice, speed=SPEED, lang=LANG, is_phonemes=True)
    return np.asarray(a, dtype=np.float32).ravel(), sr, ph
def samples():
    import imageio_ffmpeg
    os.makedirs("voice_samples", exist_ok=True)
    for v in ("am_puck", "am_fenrir", "af_nova", "af_heart"):
        p = []
        for i in (0, 3):
            a, sr, _ = say(" ".join(SCENES[i][1]), v); p += [a, np.zeros(int(.5 * sr), np.float32)]
        subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), "-y", "-loglevel", "error", "-f", "f32le", "-ar", str(sr), "-ac", "1", "-i", "-", "-af", "loudnorm=I=-14:TP=-1.5", "-ar", "48000", "-b:a", "192k", f"voice_samples/{v}.mp3"], input=np.concatenate(p).tobytes(), check=True)
        print(v, round(sum(map(len, p)) / sr, 1), "s")
def record(voice):
    os.makedirs("audio", exist_ok=True); out = []
    for i, (name, lines) in enumerate(SCENES, 1):
        a, sr, ph = say(" ".join(lines), voice); sf.write(f"audio/{i:02d}_{name}.wav", a, sr, subtype="FLOAT"); dur = len(a) / sr
        w = int(sr * .01); rms = np.array([np.sqrt(np.mean(a[j:j + w] ** 2)) for j in range(0, len(a) - w, w)]); sm = np.convolve(rms, np.ones(11) / 11, 'same')
        lens = [len(k.tokenizer.phonemize(l, lang=LANG)) for l in lines]; starts = [0.]; msg = []
        for n in range(1, len(lines)):
            est = dur * sum(lens[:n]) / sum(lens); lo, hi = int(max(starts[-1] + .5, est - .8) * 100), int(min(dur - .4, est + .8) * 100)
            m = min(range(lo, hi), key=lambda j: sm[j] / rms.max() + .06 * abs(j / 100 - est)); e = m   # quietest spot near the estimate
            while e < hi + 40 and rms[e] < .12 * rms.max(): e += 1                                      # then the next word's onset
            starts.append(round(e / 100 - .04, 3)); msg.append(f"{est:.2f}>{starts[-1]:.2f}(q{sm[m] / rms.max():.2f})")
        print(name, round(dur, 2), *msg); out.append(dict(name=name, dur=dur, starts=starts))
    json.dump(out, open("audio/timing.json", "w"), indent=1); print("total", round(sum(o["dur"] for o in out) + .35 * len(out) + 1, 2))
if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else "am_puck"
    samples() if a == "samples" else record(a)
