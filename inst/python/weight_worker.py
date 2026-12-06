"""One loopback worker per chain; numerical inputs retain the old file interface."""
from pathlib import Path
import json
import os
import secrets
import socket
import sys
import time
import traceback
from mixture_io import run_proposal


def serve(directory, ready_file, timeout=120.0):
    directory, ready_file = Path(directory), Path(ready_file)
    token = secrets.token_hex(16)  # Independent of NumPy and R random streams.
    count, reason = 0, 'startup_error'
    started = time.perf_counter()
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as server:
            server.bind(('127.0.0.1', 0))
            server.listen(1)
            server.settimeout(60.0)
            temp = ready_file.with_suffix('.tmp')
            with open(temp, 'w', encoding='ascii') as f:
                f.write(f'{server.getsockname()[1]} {os.getpid()} {token}\n')
            os.replace(temp, ready_file)
            conn, _ = server.accept()
            with conn:
                conn.settimeout(timeout)
                conn.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
                with conn.makefile('rwb') as stream:
                    if stream.readline(256) != f'HELLO {token}\n'.encode('ascii'):
                        raise RuntimeError('Worker handshake mismatch')
                    stream.write(b'READY 1\n'); stream.flush()
                    while True:
                        line = stream.readline(256)
                        if not line:
                            reason = 'parent_closed'; break
                        if line == b'STOP\n':
                            reason = 'normal'; break
                        if line != f'RUN {count + 1}\n'.encode('ascii'):
                            raise RuntimeError('Worker request sequence mismatch')
                        try:
                            run_proposal(directory)
                        except Exception:
                            traceback.print_exc()
                            stream.write(f'ERROR {count + 1}\n'.encode('ascii')); stream.flush()
                            reason = 'proposal_error'; break
                        count += 1
                        stream.write(f'OK {count}\n'.encode('ascii')); stream.flush()
    except Exception:
        traceback.print_exc()
        reason = 'worker_error'
        raise
    finally:
        ready_file.unlink(missing_ok=True)
        (directory / 'persistent_worker.json').write_text(json.dumps({
            'pid': os.getpid(), 'completed_requests': count,
            'shutdown_reason': reason, 'elapsed_seconds': time.perf_counter() - started
        }, indent=2))


if __name__ == '__main__':
    serve(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 120.0)
