"""Shared artifact writing for CB-005 onward."""
import json, os, platform, re, subprocess, sys, tempfile, time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# Experiment ids and artifact names must be single path components. Anything
# with a separator or parent reference could write evidence outside the
# experiment folder and silently overwrite unrelated files.
_SAFE_COMPONENT = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def _safe_component(value, kind):
    if not isinstance(value, str) or not _SAFE_COMPONENT.match(value) or ".." in value:
        raise ValueError(f"{kind} must be a single safe path component; got {value!r}")
    return value


def _atomic_write_text(path, text):
    """Write via a temp file in the same folder, then rename over the target.

    A killed or crashed run can no longer leave a truncated artifact that a
    later reader mistakes for complete evidence.
    """
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=path.name + ".", suffix=".part")
    try:
        with os.fdopen(fd, "w") as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


class Experiment:
    def __init__(self, exp_id):
        self.id = _safe_component(exp_id, "experiment id")
        self.out = ROOT / "experiments" / self.id
        self.out.mkdir(parents=True, exist_ok=True)
        self.start = time.time(); self.log = []
        self.started = datetime.now(timezone.utc).isoformat()
        self.say(f"{exp_id} started {self.started}")

    def say(self, s):
        print(s, flush=True); self.log.append(str(s))

    def write_json(self, name, obj):
        _safe_component(name, "artifact name")
        # allow_nan=False so a NaN or infinite metric fails here instead of
        # landing as invalid JSON that strict parsers reject downstream.
        text = json.dumps(obj, indent=2, default=str, allow_nan=False) + "\n"
        _atomic_write_text(self.out / name, text)

    def finish(self, title, hypothesis, config, report):
        runtime = time.time() - self.start
        self.write_json("experiment_metadata.json",
                        {"experiment_id": self.id, "title": title, "hypothesis": hypothesis,
                         "started_utc": self.started, "runtime_seconds": runtime,
                         "config": config, "hardware": "CPU only, no GPU"})
        env = [f"python={sys.version}", f"platform={platform.platform()}",
               f"cpu_count={os.cpu_count()}"]
        try:
            env.append(subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True))
        except Exception as e:
            env.append(str(e))
        _atomic_write_text(self.out / "environment.txt", "\n".join(env))
        _atomic_write_text(self.out / "analysis_report.md", report)
        self.say(f"Completed in {runtime:.1f}s")
        _atomic_write_text(self.out / "run.log", "\n".join(self.log) + "\n")
        return runtime
