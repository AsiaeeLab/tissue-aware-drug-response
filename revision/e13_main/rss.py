"""Read-only Linux RSS sampler. The worker sends stage names and boundary RSS."""
import os
import select
import sys


def monitor(pid):
    peaks = {}
    stage = None
    pending = b""
    with open(f"/proc/{pid}/status", encoding="ascii") as status:
        while True:
            if select.select([0], [], [], 0.02)[0]:
                data = os.read(0, 4096)
                if not data:
                    break
                pending += data
                while b"\n" in pending:
                    line, pending = pending.split(b"\n", 1)
                    name, rss = line.decode("ascii").split()
                    if name == "end":
                        peaks[stage] = max(peaks[stage], int(rss))
                        stage = None
                    else:
                        stage = name
                        peaks[name] = max(peaks.get(name, 0), int(rss))
            if stage:
                status.seek(0)
                for line in status:
                    if line.startswith("VmRSS:"):
                        peaks[stage] = max(peaks[stage], int(line.split()[1]))
                        break
    for name, peak in peaks.items():
        print(name, peak)


if __name__ == "__main__":
    try:
        monitor(int(sys.argv[1]))
    except ProcessLookupError:
        # SIGKILL of the parent leaves no fold to report.
        pass
