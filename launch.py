"""Start the local app once, then open the browser. No editor required."""
import json
import webbrowser
import os
import signal
import socket
from pathlib import Path
import subprocess
import sys
import time
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent
RUNTIME = ROOT / 'runtime'
RUNTIME.mkdir(exist_ok=True)
URL = 'http://127.0.0.1:8051'
EXPECTED_VERSION = '2.5'

def running_server(url=None):
    try:
        with urlopen((url or URL) + '/api/health', timeout=1) as response:
            info = json.load(response)
            return info if info.get('app') == 'NMR Workbench' and info.get('instance') == str(ROOT) else None
    except Exception:
        return None

def ready():
    info = running_server()
    return bool(info and info.get('version') == EXPECTED_VERSION)

def error(message):
    print(message, file=sys.stderr)
    raise SystemExit(1)

def stop_outdated_server():
    info = running_server()
    if not info or info.get('version') == EXPECTED_VERSION:
        return
    try:
        pid = int((RUNTIME / 'server.pid').read_text().strip())
        if pid <= 1:
            raise ValueError('Invalid server PID')
        command = subprocess.check_output(['/bin/ps', '-p', str(pid), '-o', 'command='], text=True).strip()
        if str(ROOT / 'app.py') not in command:
            raise ValueError('The process does not belong to this workspace')
        os.kill(pid, signal.SIGTERM)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        error('An older NMR server is still running and could not be restarted: '+str(exc)+'. Save open work, then use Stop NMR.command and open this app again.')
    for _ in range(50):
        if not running_server():
            return
        time.sleep(.1)
    error('The older NMR server has not stopped yet. Wait a moment, then open the app again.')

def main():
    select_server_address()
    stop_outdated_server()
    start_and_open()

def port_available(port):
    with socket.socket() as sock:
        try:
            sock.bind(('127.0.0.1', port))
            return True
        except OSError as exc:
            import errno
            if exc.errno == errno.EADDRINUSE:
                return False
            raise

def select_server_address():
    global URL
    candidates = list(range(8051, 8061))
    try:
        saved = (RUNTIME / 'server-url.txt').read_text().strip()
        port = int(saved.rsplit(':', 1)[1])
        if saved == f'http://127.0.0.1:{port}' and port in candidates:
            candidates.remove(port)
            candidates.insert(0, port)
    except (OSError, ValueError, IndexError):
        pass
    for port in candidates:
        candidate = f'http://127.0.0.1:{port}'
        if running_server(candidate) or port_available(port):
            URL = candidate
            return
    error('No available local port between 8051 and 8060. Close an unused local service and try again.')

def start_and_open():
    if not ready():
        with (RUNTIME / 'server.log').open('a') as logfile:
            environment = dict(os.environ)
            environment['NMR_PORT'] = URL.rsplit(':', 1)[1]
            process = subprocess.Popen([sys.executable, '-B', str(ROOT / 'app.py')], cwd=ROOT,
                stdout=logfile, stderr=logfile, stdin=subprocess.DEVNULL,
                env=environment, start_new_session=True)
        for _ in range(100):
            if ready(): break
            if process.poll() is not None:
                error('The app could not start. See runtime/server.log in the NMR_Workbench folder. Address: '+URL)
            time.sleep(.2)
        else:
            error('Startup is taking longer than expected. See runtime/server.log, or open '+URL+' in your browser.')
        (RUNTIME / 'server.pid').write_text(str(process.pid))
    (RUNTIME / 'server-url.txt').write_text(URL)
    if '--no-browser' not in sys.argv:
        webbrowser.open(URL)

if __name__ == '__main__':
    main()
