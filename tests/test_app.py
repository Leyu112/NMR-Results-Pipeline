import io
import os
import sys
import tempfile
import unittest
from pathlib import Path

WORK = tempfile.TemporaryDirectory()
os.environ['NMR_WORKBENCH_DATA'] = WORK.name
os.environ['NMR_SKIP_IMPORT'] = '1'
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import app as server

def sample():
    import numpy as np
    x = np.linspace(0, 8, 33)
    y = 2 * np.maximum(0, 1 - np.abs(x - 2)) + np.maximum(0, 1 - np.abs(x - 6))
    return '\n'.join(f'{v} {ppm}' for ppm,v in zip(x,y)).encode()

class WorkbenchTest(unittest.TestCase):
    def setUp(self):
        self.client = server.app.test_client()
        self.g = self.client.post('/api/groups', json={'name':'Test scope','kind':'scope'}).get_json()
        self.r = self.client.post('/api/experiments',json={'group_id':self.g['id'],'a':self.g['axes_a'][0],'b':self.g['axes_b'][0]}).get_json()

    def upload(self):
        response = self.client.post('/api/experiments/'+self.r['id']+'/spectrum',data={'revision':str(self.r['revision']),'file':(io.BytesIO(sample()),'spectrum.txt')})
        self.assertEqual(response.status_code,200,response.get_json())
        self.r = response.get_json()

    def setup_quant(self):
        self.upload()
        self.r['result_type'] = 'yield'
        self.r['settings']['limiting_mmol']=.1
        self.r['is_mass_mg']=1.6819
        self.r['integrals']=[{'x1':1,'x2':3,'role':'product','h_count':1},{'x1':5,'x2':7,'role':'internal_standard','h_count':1}]

    def test_independent_experiment_upload_preview_save_and_repeat(self):
        for kind in ('scope', 'control'):
            g = self.client.post('/api/groups', json={'name':'Independent '+kind,'kind':kind}).get_json()
            response = self.client.post('/api/experiments', json={'group_id':g['id'],'standalone':True})
            self.assertEqual(response.status_code, 200, response.get_json())
            self.r = response.get_json()
            self.assertTrue(self.r['standalone'])
            self.assertEqual((self.r['a'], self.r['b']), ('', ''))
            self.upload()
            preview = self.client.post('/api/experiments/'+self.r['id']+'/preview', json=self.r)
            self.assertEqual(preview.status_code, 200, preview.get_json())
            self.assertIsNotNone(preview.get_json()['figure'])
            self.r.update(name='Preview sample', finalize=True)
            saved = self.client.put('/api/experiments/'+self.r['id'], json=self.r).get_json()
            self.assertEqual(saved['result_type'], 'unset')
            self.assertIsNone(saved['yield_percent'])
            reopened = self.client.get('/api/experiments/'+self.r['id']).get_json()['record']
            self.assertEqual(reopened['name'], 'Preview sample')
            self.assertTrue(reopened['standalone'])
            repeat = self.client.post('/api/experiments', json={'group_id':g['id'],'reference_id':saved['id']})
            self.assertEqual(repeat.status_code, 200, repeat.get_json())
            self.assertTrue(repeat.get_json()['standalone'])
            self.assertIsNone(repeat.get_json()['spectrum'])
            state = self.client.get('/api/state').get_json()
            current = next(item for item in state['groups'] if item['id'] == g['id'])
            self.assertEqual(current['axes_a'], g['axes_a'])
            self.assertEqual(current['axes_b'], g['axes_b'])
            self.assertEqual(self.client.post('/api/experiments', json={'group_id':g['id']}).status_code, 400)

    def test_shared_baseline_preview_calculate_and_save(self):
        self.setup_quant()
        self.assertEqual(self.r['baseline_mode'], 'as_imported')
        for mode in ('global_lowest_1', 'global_lowest_3', 'global_lowest_5', 'as_imported'):
            self.r['baseline_mode'] = mode
            self.r['baseline_value'] = 999
            preview = self.client.post('/api/experiments/'+self.r['id']+'/preview', json=self.r)
            self.assertEqual(preview.status_code, 200, preview.get_json())
            self.assertEqual(preview.get_json()['baseline_value'], 0)
            calc = self.client.post('/api/experiments/'+self.r['id']+'/calculate', json=self.r).get_json()
            self.assertAlmostEqual(calc['calculation']['nmr_yield_percent'], 20)
        self.r['finalize'] = True
        saved = self.client.put('/api/experiments/'+self.r['id'], json=self.r).get_json()
        self.assertEqual(saved['baseline_mode'], 'as_imported')
        self.assertEqual(saved['baseline_value'], 0)
        reopened = self.client.get('/api/experiments/'+self.r['id']).get_json()
        self.assertAlmostEqual(reopened['record']['yield_percent'], 20)

    def test_unselected_result_can_be_saved_without_spectrum_or_integrals(self):
        self.assertEqual(self.r['result_type'], 'unset')
        self.r.update(name='Unmeasured experiment', notes='Analyze later', finalize=True)
        response = self.client.put('/api/experiments/'+self.r['id'], json=self.r)
        self.assertEqual(response.status_code, 200, response.get_json())
        self.r = response.get_json()
        self.assertEqual(self.r['status'], 'draft')
        self.assertIsNone(self.r['yield_percent'])
        self.assertEqual(self.r['result_type'], 'unset')
        self.upload()
        self.assertEqual(self.r['result_type'], 'unset')
        self.r['finalize'] = True
        saved = self.client.put('/api/experiments/'+self.r['id'], json=self.r).get_json()
        self.assertEqual(saved['notes'], 'Analyze later')
        self.assertEqual(saved['result_type'], 'unset')
        self.assertIsNone(saved['yield_percent'])
        self.assertEqual(saved['status'], 'draft')
        saved['result_type'] = 'yield'; saved['finalize'] = True
        self.assertEqual(self.client.put('/api/experiments/'+self.r['id'], json=saved).status_code, 400)

    def test_legacy_empty_default_is_unset_but_explicit_choices_survive(self):
        legacy = dict(self.r, result_type='yield')
        legacy.pop('result_selection_version')
        self.assertEqual(server.result_selection(dict(legacy))['result_type'], 'unset')
        for change in ({'result_selection_version':1}, {'status':'complete'}, {'yield_percent':0}, {'integrals':[{'role':'product'}]}):
            self.assertEqual(server.result_selection(dict(legacy, **change))['result_type'], 'yield')

    def test_calculation_full_resolution_and_persistence(self):
        self.setup_quant()
        response=self.client.post('/api/experiments/'+self.r['id']+'/calculate',json=self.r)
        self.assertEqual(response.status_code,200,response.get_json())
        self.assertAlmostEqual(response.get_json()['calculation']['nmr_yield_percent'],20,places=7)
        self.r['finalize']=True
        saved=self.client.put('/api/experiments/'+self.r['id'],json=self.r).get_json()
        self.assertAlmostEqual(saved['yield_percent'],20)
        reopened=self.client.get('/api/experiments/'+self.r['id']).get_json()
        self.assertEqual(len(reopened['record']['integrals']),2)
        self.assertEqual(reopened['record']['yield_percent'],saved['yield_percent'])
        self.assertTrue((Path(WORK.name)/'experiments'/self.r['id']/'record.json').is_file())

    def test_group_rename_preserves_experiments_and_defaults(self):
        self.setup_quant(); self.r['finalize'] = True
        saved = self.client.put('/api/experiments/'+self.r['id'], json=self.r).get_json()
        url = '/api/groups/'+self.g['id']
        response = self.client.put(url, json={'name':'Renamed scope', 'revision':self.g['revision']})
        self.assertEqual(response.status_code, 200)
        renamed = response.get_json()
        self.assertEqual(renamed['name'], 'Renamed scope')
        for key in ['id', 'settings', 'axes_a', 'axes_b', 'kind']:
            self.assertEqual(renamed[key], self.g[key])
        self.assertEqual(server.load('experiments', self.r['id']), saved)
        self.assertEqual(self.client.put(url, json={'name':'Stale', 'revision':self.g['revision']}).status_code, 409)
        self.assertEqual(self.client.put(url, json={'name':'  ', 'revision':renamed['revision']}).status_code, 400)
        self.assertEqual(server.load('groups', self.g['id'])['name'], 'Renamed scope')

    def test_qualitative_results_are_distinct_and_not_zero(self):
        self.upload()
        for mode in ['no_target','no_conversion']:
            self.r.update(result_type=mode,finalize=True)
            response=self.client.put('/api/experiments/'+self.r['id'],json=self.r)
            self.assertEqual(response.status_code,200,response.get_json())
            self.r=response.get_json()
            self.assertIsNone(self.r['yield_percent'])
            self.assertIsNone(self.r['conversion_percent'])
            self.assertEqual(self.r['result_type'],mode)
        data=self.client.get('/api/groups/'+self.g['id']+'/export').data.decode('utf-8-sig')
        self.assertIn('no_conversion',data)

    def test_amount_change_invalidates_result_and_conflict_prevents_overwrite(self):
        self.setup_quant(); self.r['finalize']=True
        saved=self.client.put('/api/experiments/'+self.r['id'],json=self.r).get_json()
        conflict=self.client.put('/api/experiments/'+self.r['id'],json=self.r)
        self.assertEqual(conflict.status_code,409)
        saved.update(is_mass_mg=2,finalize=False)
        updated=self.client.put('/api/experiments/'+self.r['id'],json=saved).get_json()
        self.assertIsNone(updated['yield_percent']);self.assertEqual(updated['status'],'draft')

    def test_replacement_spectrum_clears_old_integration(self):
        self.setup_quant();self.r['finalize']=True
        self.r=self.client.put('/api/experiments/'+self.r['id'],json=self.r).get_json()
        old=self.r['spectrum']['path'];self.upload()
        self.assertEqual(self.r['integrals'],[]);self.assertIsNone(self.r['yield_percent'])
        self.assertTrue((Path(WORK.name)/old).exists())

    def test_repeats_inherit_conditions_not_measurements(self):
        self.setup_quant();self.r['finalize']=True
        self.r=self.client.put('/api/experiments/'+self.r['id'],json=self.r).get_json()
        clone=self.client.post('/api/experiments',json={'group_id':self.g['id'],'reference_id':self.r['id']}).get_json()
        self.assertEqual(clone['settings']['limiting_mmol'],.1)
        self.assertIsNone(clone['is_mass_mg']);self.assertIsNone(clone['spectrum']);self.assertEqual(clone['integrals'],[])

    def test_invalid_inputs_and_single_column(self):
        self.setup_quant();self.r['is_mass_mg']=-1
        self.assertEqual(self.client.post('/api/experiments/'+self.r['id']+'/calculate',json=self.r).status_code,400)
        self.r['is_mass_mg']=1.6819;self.r['integrals'][0]['x1']=-50
        self.assertEqual(self.client.post('/api/experiments/'+self.r['id']+'/calculate',json=self.r).status_code,400)
        text='# LEFT = 3 ppm. RIGHT = 1 ppm. SIZE = 3\n1\n2\n3\n'
        s=server.core.parse_txt_contents(text)
        self.assertEqual(list(s.x),[1,2,3]);self.assertEqual(list(s.y),[3,2,1])

    def test_rename_substrate_keeps_results_and_updates_all_repeats(self):
        self.setup_quant(); self.r['finalize'] = True
        self.r = self.client.put('/api/experiments/'+self.r['id'], json=self.r).get_json()
        repeat = self.client.post('/api/experiments', json={'group_id':self.g['id'],'reference_id':self.r['id']}).get_json()
        for axis, name in [('a', 'Edited alkene'), ('b', 'Edited diazonium')]:
            old = self.g['axes_'+axis][0]
            payload = dict(axis=axis, old=old, name=name, revision=self.g['revision'])
            response = self.client.post('/api/groups/'+self.g['id']+'/rename-substrate', json=payload)
            self.assertEqual(response.status_code, 200, response.get_json())
            self.g = response.get_json()['group']
            saved = server.load('experiments', self.r['id'])
            self.assertEqual(saved[axis], name)
            self.assertEqual(server.load('experiments', repeat['id'])[axis], name)
            self.assertAlmostEqual(saved['yield_percent'], 20)
            self.assertEqual(saved['spectrum'], self.r['spectrum'])
            self.assertEqual(saved['integrals'], self.r['integrals'])
            self.assertEqual(self.client.post('/api/groups/'+self.g['id']+'/rename-substrate',json=payload).status_code,409)

    def test_rename_rejects_collision_and_stale_active_record(self):
        self.g = self.client.put('/api/groups/'+self.g['id'],json={'axis':'a','value':'Other','revision':self.g['revision']}).get_json()
        payload = dict(axis='a',old=self.r['a'],name='Other',revision=self.g['revision'])
        endpoint = '/api/groups/'+self.g['id']+'/rename-substrate'
        self.assertEqual(self.client.post(endpoint,json=payload).status_code,400)
        payload.update(name='Renamed',record_id=self.r['id'],record_revision=0)
        self.assertEqual(self.client.post(endpoint,json=payload).status_code,409)
        self.assertEqual(server.load('groups',self.g['id']), self.g)
        self.assertEqual(server.load('experiments',self.r['id']), self.r)

    def test_calculation_defaults_apply_to_new_experiments_only(self):
        defaults = dict(self.g['settings'], limiting_mmol=0.2, is_mw=150, is_h=3, is_purity=0.98, crude_total_mass_mg=125.5)
        response = self.client.put('/api/groups/'+self.g['id'], json={'settings':defaults,'revision':self.g['revision']})
        self.assertEqual(response.status_code, 200)
        fresh = self.client.post('/api/experiments', json={'group_id':self.g['id'],'a':self.r['a'],'b':self.r['b']}).get_json()
        self.assertEqual(fresh['settings'], defaults)
        self.assertEqual(fresh['crude_total_mass_mg'], 125.5)
        self.assertIsNone(fresh['crude_aliquot_mass_mg'])
        self.assertIsNone(fresh['is_mass_mg'])
        self.assertEqual(fresh['integrals'], [])
        self.assertEqual(server.load('experiments',self.r['id'])['settings'], self.r['settings'])
        self.assertIsNone(server.load('experiments',self.r['id'])['crude_total_mass_mg'])

    def test_crude_default_repeats_validation_and_clearing(self):
        group_url = '/api/groups/'+self.g['id']
        self.g = self.client.put(group_url, json={'settings':dict(self.g['settings'], crude_total_mass_mg=100),'revision':self.g['revision']}).get_json()
        self.r.update(crude_total_mass_mg=77, crude_aliquot_mass_mg=5, is_mass_mg=1)
        self.r = self.client.put('/api/experiments/'+self.r['id'],json=self.r).get_json()
        repeat = self.client.post('/api/experiments',json={'group_id':self.g['id'],'reference_id':self.r['id']}).get_json()
        self.assertEqual(repeat['crude_total_mass_mg'],100)
        self.assertIsNone(repeat['crude_aliquot_mass_mg'])
        self.assertIsNone(repeat['is_mass_mg'])
        for bad in [-1,0,'invalid']:
            response = self.client.put(group_url,json={'settings':dict(self.g['settings'],crude_total_mass_mg=bad),'revision':self.g['revision']})
            self.assertEqual(response.status_code,400)
        response = self.client.put(group_url,json={'settings':dict(self.g['settings'],crude_total_mass_mg=None),'revision':self.g['revision']})
        self.assertEqual(response.status_code,200)
        fresh = self.client.post('/api/experiments',json={'group_id':self.g['id'],'a':self.r['a'],'b':self.r['b']}).get_json()
        self.assertIsNone(fresh['crude_total_mass_mg'])
        self.assertEqual(server.load('experiments',self.r['id'])['crude_total_mass_mg'],77)

    def test_zero_is_retained_and_no_cross_group_reference(self):
        self.setup_quant();self.r['integrals'][0].update(x1=3.25,x2=4.25)
        r=self.client.post('/api/experiments/'+self.r['id']+'/calculate',json=self.r)
        self.assertEqual(r.status_code,200,r.get_json());self.assertEqual(r.get_json()['calculation']['nmr_yield_percent'],0)
        other=self.client.post('/api/groups',json={'name':'Other','kind':'scope'}).get_json()
        response=self.client.post('/api/experiments',json={'group_id':other['id'],'reference_id':self.r['id']})
        self.assertEqual(response.status_code,400)

if __name__=='__main__': unittest.main()
