"""Fresh-install checks use a disposable empty database."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import io
import launch

class DistributionTest(unittest.TestCase):
    def test_fresh_workspace_and_local_plotly(self):
        with tempfile.TemporaryDirectory() as folder:
            env = dict(os.environ, NMR_WORKBENCH_DATA=folder)
            result = subprocess.run([sys.executable, '-B', '-c', "import app; c=app.app.test_client(); s=c.get('/api/state').get_json(); assert len(s['groups'])==2 and s['records']==[]; r=c.get('/static/plotly.min.js'); assert r.status_code==200 and b'plotly.js' in r.data; print('clean startup')"], env=env, capture_output=True, text=True, cwd=Path(__file__).resolve().parents[1])
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_same_app_in_other_folder_is_not_reused(self):
        body = json.dumps({'app':'NMR Workbench','version':launch.EXPECTED_VERSION,'instance':'another-workspace'}).encode()
        with patch.object(launch, 'urlopen', return_value=io.BytesIO(body)):
            self.assertIsNone(launch.running_server())
