import contextlib
import io
from pathlib import Path
import signal
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import launch


class LauncherTest(unittest.TestCase):
    def test_other_app_port_is_skipped(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(launch, 'URL', launch.URL), patch.object(launch, 'RUNTIME', Path(folder)), patch.object(launch, 'running_server', return_value=None), patch.object(launch, 'port_available', side_effect=lambda port: port == 8052), patch.object(launch.os, 'kill') as kill:
            launch.select_server_address()
            self.assertEqual(launch.URL, 'http://127.0.0.1:8052')
            kill.assert_not_called()

    def test_saved_address_is_reused(self):
        with tempfile.TemporaryDirectory() as folder:
            runtime = Path(folder)
            (runtime / 'server-url.txt').write_text('http://127.0.0.1:8052')
            with patch.object(launch, 'URL', launch.URL), patch.object(launch, 'RUNTIME', runtime), patch.object(launch, 'running_server', return_value={'version':launch.EXPECTED_VERSION}), patch.object(launch, 'port_available') as available:
                launch.select_server_address()
                self.assertEqual(launch.URL, 'http://127.0.0.1:8052')
                available.assert_not_called()

    def test_current_server_is_reused(self):
        with patch.object(launch, 'running_server', return_value={'version':launch.EXPECTED_VERSION}), patch.object(launch.os, 'kill') as kill:
            launch.stop_outdated_server()
            kill.assert_not_called()

    def test_old_server_in_this_workspace_is_restarted(self):
        with tempfile.TemporaryDirectory() as folder:
            runtime = Path(folder)
            (runtime/'server.pid').write_text('12345')
            with patch.object(launch, 'RUNTIME', runtime), patch.object(launch, 'running_server', side_effect=[{'version':'2.0'}, None]), patch.object(launch.subprocess, 'check_output', return_value='python -B '+str(launch.ROOT/'app.py')), patch.object(launch.os, 'kill') as kill:
                launch.stop_outdated_server()
                kill.assert_called_once_with(12345, signal.SIGTERM)

    def test_stale_pid_never_stops_another_application(self):
        with tempfile.TemporaryDirectory() as folder:
            runtime = Path(folder)
            (runtime/'server.pid').write_text('12345')
            with patch.object(launch, 'RUNTIME', runtime), patch.object(launch, 'running_server', return_value={'version':'2.0'}), patch.object(launch.subprocess, 'check_output', return_value='python another-app.py'), patch.object(launch.os, 'kill') as kill, contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    launch.stop_outdated_server()
                kill.assert_not_called()


if __name__ == '__main__':
    unittest.main()
