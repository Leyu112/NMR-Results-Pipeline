"""Local NMR workbench. All calculation routines are reused from nmr_core.py."""
from __future__ import annotations
import csv
import io
import json
import math
import os
import sqlite3
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlparse

import numpy as np
from flask import Flask, jsonify, request, send_file, send_from_directory
from werkzeug.utils import secure_filename
import nmr_core as core

ROOT = Path(__file__).resolve().parent
DATA = Path(os.environ.get('NMR_WORKBENCH_DATA', str(ROOT / 'data'))).resolve()
DATA.mkdir(parents=True, exist_ok=True)
DB = DATA / 'workbench.sqlite'
app = Flask(__name__, static_folder=str(ROOT / 'static'))
app.config['MAX_CONTENT_LENGTH'] = 40 * 1024 * 1024
BASE = dict(condition_name='', solvent='', catalyst='', additive='', temperature_C=None,
            time_h=None, limiting_mmol=None, substrate_mmol=None, is_name='1,3,5-trimethoxybenzene',
            is_mw=168.19, is_h=9, is_purity=1, sample_basis='entire_crude', crude_total_mass_mg=None, notes='')
MODES = {'unset', 'yield', 'no_target', 'no_conversion'}
BASELINES = {'as_imported', 'boundary_line', 'fixed', 'edge_median', 'adjacent_bands', 'topspin_poly'} | set(core.GLOBAL_BASELINE_RANKS)

def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')

def ident(prefix):
    return prefix + '_' + uuid.uuid4().hex[:12]

@contextmanager
def connect():
    c = sqlite3.connect(DB, timeout=15)
    try:
        c.execute('PRAGMA journal_mode=WAL')
        with c:
            yield c
    finally:
        c.close()

def clean(value):
    if isinstance(value, dict): return {k: clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, (np.floating, float)): return float(value) if math.isfinite(value) else None
    if isinstance(value, np.integer): return int(value)
    return value

def dump(value): return json.dumps(clean(value), ensure_ascii=False, allow_nan=False)

def fail(message, code=400):
    from werkzeug.exceptions import HTTPException
    e = HTTPException(description=message)
    e.code = code
    raise e

def load(table, key):
    assert table in ('groups', 'experiments')
    with connect() as c: row = c.execute(f'SELECT body FROM {table} WHERE id=?', (key,)).fetchone()
    if not row: fail('Record not found.', 404)
    obj = json.loads(row[0])
    return result_selection(obj) if table == 'experiments' else obj

def result_selection(r):
    # Older empty drafts used Numerical yield before any user choice existed.
    if not r.get('result_selection_version') and r.get('result_type') == 'yield' and r.get('status') == 'draft' and r.get('yield_percent') is None and not r.get('integrals'):
        r['result_type'] = 'unset'
    return r

def all_rows(table):
    assert table in ('groups', 'experiments')
    with connect() as c: rows = c.execute(f'SELECT body FROM {table} ORDER BY rowid').fetchall()
    return [result_selection(json.loads(r[0])) if table == 'experiments' else json.loads(r[0]) for r in rows]

def save(table, obj, expected=None):
    assert table in ('groups', 'experiments')
    with connect() as c:
        c.execute('BEGIN IMMEDIATE')
        old = c.execute(f'SELECT body FROM {table} WHERE id=?', (obj['id'],)).fetchone()
        previous = json.loads(old[0]) if old else None
        if previous and expected != previous['revision']:
            fail('This record changed in another window. Reload before saving.', 409)
        obj['revision'] = (previous['revision'] if previous else 0) + 1
        obj['updated_at'] = now()
        if previous:
            c.execute('INSERT INTO history VALUES(?,?,?,?)', (ident('h'), table, obj['id'], dump(previous)))
        c.execute(f'INSERT INTO {table}(id,body) VALUES(?,?) ON CONFLICT(id) DO UPDATE SET body=excluded.body', (obj['id'], dump(obj)))
    snapshot(table, obj)
    return obj

def snapshot(table, obj):
    folder = DATA / ('experiments' if table == 'experiments' else 'groups') / obj['id']
    folder.mkdir(parents=True, exist_ok=True)
    tmp = folder / ('.record.' + uuid.uuid4().hex + '.tmp')
    tmp.write_text(dump(obj), encoding='utf-8')
    tmp.replace(folder / 'record.json')

def text(value, limit=500): return str(value or '').strip()[:limit]

def num(value, label, required=False, positive=False):
    if value is None or value == '':
        if required: fail(f'Enter {label}.')
        return None
    try: n = float(value)
    except (ValueError, TypeError): fail(f'{label} must be a number.')
    if not math.isfinite(n) or (positive and n <= 0): fail(f'{label} must be a finite positive number.' if positive else f'{label} must be finite.')
    return n

def settings(raw):
    raw = raw if isinstance(raw, dict) else {}
    result = dict(BASE)
    for key in BASE:
        if key not in raw: continue
        if key == 'crude_total_mass_mg':
            result[key] = num(raw[key], 'default total crude mass (mg)', positive=True)
        elif key in ('temperature_C', 'time_h', 'limiting_mmol', 'substrate_mmol', 'is_mw', 'is_h', 'is_purity'):
            result[key] = num(raw[key], key)
        else: result[key] = text(raw[key], 4000 if key == 'notes' else 250)
    if result['sample_basis'] not in ('entire_crude', 'weighed_aliquot'): fail('Choose a valid sampling basis.')
    return result

def new_group(name, kind, raw=None):
    return dict(id=ident('g'), name=text(name, 100), kind=kind,
                axes_a=['Alkene A'], axes_b=['Diazonium B'],
                settings=settings(raw), created_at=now())

def new_record(g, a, b, name='', change='', reference_id=None):
    return dict(id=ident('e'), group_id=g['id'], a=text(a, 200), b=text(b, 200),
                name=text(name, 150), change=text(change, 2000), reference_id=reference_id,
                settings=dict(g['settings']), is_mass_mg=None, is_amount_mmol=None, is_method='mass',
                crude_total_mass_mg=g['settings'].get('crude_total_mass_mg'), crude_aliquot_mass_mg=None, product='', notes='',
                result_type='unset', result_selection_version=1, conversion_basis='A', yield_percent=None, conversion_percent=None,
                status='draft', spectrum=None, integrals=[], peaks=[], ppm_offset=0,
                baseline_mode='as_imported', baseline_value=0, created_at=now())

def source_path(r):
    if not r.get('spectrum'): return None
    p = (DATA / r['spectrum']['path']).resolve()
    if not p.is_relative_to(DATA) or not p.is_file(): fail('The saved spectrum file is missing.', 404)
    return p

def spectrum(r):
    p = source_path(r)
    if not p: return None
    data = core.parse_txt_contents(p.read_text(encoding='utf-8', errors='replace'), r['ppm_offset'])
    if len(data.x) < 2 or not np.all(np.isfinite(data.x)) or not np.all(np.isfinite(data.y)):
        fail('The spectrum needs at least two finite numeric points.')
    return data

def draft(existing, body):
    r = dict(existing)
    r['result_selection_version'] = 1
    for key in ('name', 'product', 'notes', 'change'):
        if key in body: r[key] = text(body[key], 4000)
    for key in ('is_mass_mg', 'is_amount_mmol', 'crude_total_mass_mg', 'crude_aliquot_mass_mg', 'ppm_offset', 'baseline_value'):
        if key in body: r[key] = num(body[key], key)
    r['ppm_offset'] = r.get('ppm_offset') or 0
    r['baseline_value'] = 0 if r.get('baseline_mode') == 'as_imported' else r.get('baseline_value') or 0
    for key, allowed in [('result_type', MODES), ('conversion_basis', {'A', 'B'}), ('baseline_mode', BASELINES), ('is_method', {'mass', 'mmol'})]:
        if key in body:
            if body[key] not in allowed: fail('Invalid ' + key)
            r[key] = body[key]
    if 'settings' in body: r['settings'] = settings(body['settings'])
    if 'integrals' in body:
        if not isinstance(body['integrals'], list) or len(body['integrals']) > 200: fail('Too many integration regions.')
        r['integrals'] = []
        for item in body['integrals']:
            role = item.get('role', 'other')
            if role not in core.INTEGRAL_ROLES: fail('Invalid peak role.')
            r['integrals'].append(dict(x1=num(item.get('x1'), 'region start', True),
                                      x2=num(item.get('x2'), 'region end', True), role=role,
                                      h_count=num(item.get('h_count'), 'proton count'),
                                      compound_id=text(item.get('compound_id'), 200), notes=text(item.get('notes'), 500)))
    if 'peaks' in body:
        if not isinstance(body['peaks'], list) or len(body['peaks']) > 500: fail('Too many picked peaks.')
        r['peaks'] = [dict(x=num(p.get('x'), 'peak ppm', True), y=num(p.get('y'), 'peak height', True)) for p in body['peaks']]
    r['yield_percent'] = None
    r['conversion_percent'] = None
    r.pop('calculation', None)
    r['status'] = 'draft'
    return r

def analyze(r, require=False, figure=True):
    data = spectrum(r)
    if require and data is None: fail('Upload a spectrum first.')
    if data is not None:
        for region in r['integrals']:
            lo, hi = sorted([region['x1'], region['x2']])
            if lo == hi or lo < float(data.x.min()) or hi > float(data.x.max()): fail('Integration bounds must lie within the spectrum and have nonzero width.')
            if np.count_nonzero((data.x >= lo) & (data.x <= hi)) < 1: fail('No spectrum points lie inside an integration region.')
    if r['baseline_mode'] == 'as_imported':
        r['baseline_value'] = 0
    if data is not None and r['baseline_mode'] in core.GLOBAL_BASELINE_RANKS:
        r['baseline_value'] = core.global_baseline(data, r['baseline_mode'])
    rows = core.make_integral_rows(r['integrals'], data, r['baseline_value'], r['baseline_mode']) if data is not None else []
    result = {'integral_rows': clean(rows), 'calculation': None, 'baseline_value': r['baseline_value']}
    if require and r['result_type'] == 'yield':
        product = [row for row in rows if row['role'] == 'product']
        standard = [row for row in rows if row['role'] == 'internal_standard']
        if len(product) != 1 or len(standard) != 1: fail('Assign exactly one product region and one internal-standard region. Mark additional integration regions as Other. Peak picking is optional.')
        for row in product + standard:
            num(row['h_count'], 'proton count for ' + row['role'], True, True)
            if row['area'] is None or not math.isfinite(row['area']) or row['area'] < 0: fail('Invalid integrated area.')
        if standard[0]['area'] <= 0: fail('The internal-standard area must be greater than zero.')
        s = r['settings']
        num(s['limiting_mmol'], 'limiting reagent amount (mmol)', True, True)
        if r['is_method'] == 'mass':
            num(r['is_mass_mg'], 'actual internal-standard mass (mg)', True, True)
            num(s['is_mw'], 'internal-standard molecular weight', True, True)
            purity = num(s['is_purity'], 'internal-standard purity', True, True)
            if purity > 1: fail('Purity must be a fraction from 0 to 1.')
        else: num(r['is_amount_mmol'], 'internal-standard amount (mmol)', True, True)
        calc = core.calculate_nmr_results(rows, r['is_method'], r['is_amount_mmol'], r['is_mass_mg'],
                s['is_mw'], s['is_purity'], s['limiting_mmol'], s['substrate_mmol'], s['sample_basis'],
                r['crude_total_mass_mg'], r['crude_aliquot_mass_mg'])
        if calc['calculation_status'] != 'success': fail('Cannot calculate: ' + calc['calculation_status'].replace('_', ' '))
        if not math.isfinite(calc['nmr_yield_percent']): fail('Yield could not be calculated.')
        result['calculation'] = clean(calc)
    if figure:
        fig = core.make_figure(data, r['peaks'], r['integrals'] if data is not None else [],
                mode='view', graph_dragmode='zoom', integration_baseline_mode=r['baseline_mode'],
                integration_baseline_value=r['baseline_value'])
        fig.update_layout(height=460, margin=dict(l=30, r=20, t=35, b=50),
                          uirevision=r['id'] + ':' + str(r['ppm_offset']), paper_bgcolor='white',
                          xaxis_rangeslider_visible=False)
        if data is None:
            fig.update_layout(annotations=[dict(text='Upload a spectrum to begin.', x=.5, y=.5,
                              xref='paper', yref='paper', showarrow=False)], xaxis_visible=False, yaxis_visible=False)
        result['figure'] = json.loads(fig.to_json())
        result['load_note'] = data.load_note if data is not None else ''
    return result

def initialize():
    with connect() as c:
        c.execute('CREATE TABLE IF NOT EXISTS groups(id TEXT PRIMARY KEY,body TEXT NOT NULL)')
        c.execute('CREATE TABLE IF NOT EXISTS experiments(id TEXT PRIMARY KEY,body TEXT NOT NULL)')
        c.execute('CREATE TABLE IF NOT EXISTS history(id TEXT PRIMARY KEY,kind TEXT,record_id TEXT,body TEXT)')
    if all_rows('groups'): return
    save('groups', new_group('Main scope', 'scope'))
    save('groups', new_group('Component controls', 'control'))

@app.before_request
def local_requests():
    if request.method not in ('GET', 'HEAD', 'OPTIONS'):
        origin = request.headers.get('Origin')
        if origin and urlparse(origin).netloc != request.host: fail('Cross-origin changes are not allowed.', 403)

@app.errorhandler(Exception)
def errors(e):
    from werkzeug.exceptions import HTTPException
    if isinstance(e, HTTPException): return jsonify(error=e.description), e.code
    if isinstance(e, ValueError): return jsonify(error=str(e)), 400
    app.logger.exception('Request failed')
    return jsonify(error='The operation failed. Your previous saved record is retained. See the application log.'), 500

@app.get('/')
def index(): return send_from_directory(ROOT / 'static', 'index.html')

@app.get('/static/plotly.min.js')
def plotly_script():
    from plotly.offline import get_plotlyjs
    return app.response_class(get_plotlyjs(), mimetype='application/javascript')

@app.get('/api/health')
def health(): return jsonify(app='NMR Workbench', version='2.5', instance=str(ROOT))

@app.get('/api/state')
def state(): return jsonify(groups=all_rows('groups'), records=all_rows('experiments'))

@app.post('/api/groups')
def add_group():
    body = request.get_json()
    if body.get('kind') not in ('scope', 'control') or not text(body.get('name')): fail('Enter a group name and type.')
    g = new_group(body['name'], body['kind'], body.get('settings'))
    if body.get('a'): g['axes_a'] = [text(body['a'], 200)]
    if body.get('b'): g['axes_b'] = [text(body['b'], 200)]
    save('groups', g)
    if g['kind'] == 'control':
        r = new_record(g, g['axes_a'][0], g['axes_b'][0], 'Standard reaction', 'Full standard conditions')
        r['baseline'] = True; save('experiments', r)
    return jsonify(g)

@app.put('/api/groups/<gid>')
def edit_group(gid):
    g = load('groups', gid); body = request.get_json()
    if 'name' in body:
        if not text(body['name']): fail('Enter a group name.')
        g['name'] = text(body['name'], 100)
    if 'settings' in body: g['settings'] = settings(body['settings'])
    if 'axis' in body:
        if body['axis'] not in ('a', 'b') or not text(body.get('value')): fail('Enter a substrate name.')
        key = 'axes_' + body['axis']; value = text(body['value'], 200)
        if value not in g[key]: g[key].append(value)
    return jsonify(save('groups', g, body.get('revision')))

@app.post('/api/groups/<gid>/rename-substrate')
def rename_substrate(gid):
    body = request.get_json()
    axis, old, name = body.get('axis'), text(body.get('old'), 200), text(body.get('name'), 200)
    if axis not in ('a', 'b') or not name: fail('Enter a substrate name.')
    changed = []
    with connect() as c:
        c.execute('BEGIN IMMEDIATE')
        row = c.execute('SELECT body FROM groups WHERE id=?', (gid,)).fetchone()
        if not row: fail('Group not found.', 404)
        g = json.loads(row[0]); key = 'axes_' + axis
        if g['revision'] != body.get('revision'): fail('This group changed. Reload before renaming.', 409)
        if old not in g[key]: fail('Substrate not found.', 404)
        if name != old and name in g[key]: fail('That name already exists in this group. Use a different name.')
        records = [json.loads(r[0]) for r in c.execute('SELECT body FROM experiments').fetchall()]
        affected = [r for r in records if r['group_id'] == gid and r[axis] == old]
        if body.get('record_id'):
            active = next((r for r in affected if r['id'] == body['record_id']), None)
            if not active or active['revision'] != body.get('record_revision'):
                fail('This experiment changed in another window. Reload before renaming.', 409)
        if name == old: return jsonify(group=g)
        for table, obj in [('groups', g)] + [('experiments', r) for r in affected]:
            c.execute('INSERT INTO history VALUES(?,?,?,?)', (ident('h'), table, obj['id'], dump(obj)))
            if table == 'groups': obj[key] = [name if v == old else v for v in obj[key]]
            else: obj[axis] = name
            obj['revision'] += 1; obj['updated_at'] = now()
            c.execute(f'UPDATE {table} SET body=? WHERE id=?', (dump(obj), obj['id']))
            changed.append((table, obj))
    for table, obj in changed: snapshot(table, obj)
    return jsonify(group=g)

@app.post('/api/experiments')
def add_experiment():
    b = request.get_json(); g = load('groups', b.get('group_id'))
    a, diaz = text(b.get('a'),200), text(b.get('b'),200)
    reference = b.get('reference_id')
    standalone = b.get('standalone') is True
    if reference:
        base = load('experiments', reference)
        if base['group_id'] != g['id']: fail('Choose a reference in the same group.')
        a, diaz = base['a'], base['b']
        standalone = bool(base.get('standalone'))
    if standalone:
        a, diaz = '', ''
    else:
        if not a or not diaz: fail('Choose both substrates.')
        if a not in g['axes_a'] or diaz not in g['axes_b']: fail('Add the substrates to this group first.')
    r = new_record(g, a, diaz, b.get('name'), b.get('change'), reference)
    if standalone:
        r['standalone'] = True
        r['name'] = r['name'] or 'Untitled experiment'
    if reference:
        r['settings'] = dict(base['settings'])
        r['settings']['crude_total_mass_mg'] = g['settings'].get('crude_total_mass_mg')
    return jsonify(save('experiments', r))

@app.get('/api/experiments/<rid>')
def get_experiment(rid):
    r = load('experiments', rid)
    try: result = analyze(r)
    except Exception as e:
        r['load_warning'] = str(getattr(e, 'description', e))
        copy = dict(r); copy['integrals'] = []
        result = analyze(copy)
    return jsonify(record=r, **result)

@app.post('/api/experiments/<rid>/preview')
def preview(rid):
    r = draft(load('experiments', rid), request.get_json())
    return jsonify(analyze(r))

@app.post('/api/experiments/<rid>/calculate')
def calculate(rid):
    r = draft(load('experiments', rid), request.get_json())
    return jsonify(analyze(r, require=True, figure=False))

@app.put('/api/experiments/<rid>')
def save_experiment(rid):
    body = request.get_json(); r = draft(load('experiments', rid), body)
    if body.get('finalize') and r['result_type'] != 'unset':
        result = analyze(r, require=True, figure=False)
        if r['result_type'] == 'yield':
            r['calculation'] = result['calculation']
            r['yield_percent'] = result['calculation']['nmr_yield_percent']
            r['conversion_percent'] = result['calculation']['conversion_percent']
        # Qualitative choices are explicit results, never a numeric zero.
        r['status'] = 'complete'
    save('experiments', r, body.get('revision'))
    return jsonify(r)

@app.post('/api/experiments/<rid>/spectrum')
def upload(rid):
    r = load('experiments', rid)
    file = request.files.get('file')
    if not file or not file.filename.lower().endswith('.txt'): fail('Upload a .txt spectrum file.')
    raw = file.read()
    data = core.parse_txt_contents(raw.decode('utf-8', errors='replace'))
    if len(data.x) < 2 or not np.all(np.isfinite(data.x)) or not np.all(np.isfinite(data.y)): fail('Spectrum values must be finite and contain at least two points.')
    folder = DATA / 'experiments' / rid / 'raw'; folder.mkdir(parents=True, exist_ok=True)
    name = ident('s') + '_' + (secure_filename(file.filename) or 'spectrum.txt')
    dest = folder / name; dest.write_bytes(raw)
    previous = r.get('spectrum')
    if previous: r.setdefault('previous_spectra', []).append(previous)
    r.update(spectrum=dict(name=Path(file.filename).name, path=str(dest.relative_to(DATA))),
             integrals=[], peaks=[], yield_percent=None, conversion_percent=None, ppm_offset=0,
             result_type='unset', result_selection_version=1, status='draft')
    r.pop('calculation', None)
    try: save('experiments', r, int(request.form.get('revision', '-1')))
    except Exception: dest.unlink(missing_ok=True); raise
    return jsonify(r)

@app.get('/api/experiments/<rid>/original')
def original(rid):
    r = load('experiments', rid); p = source_path(r)
    if not p: fail('No spectrum has been uploaded.', 404)
    return send_file(p, as_attachment=True, download_name=r['spectrum']['name'])

@app.get('/api/experiments/<rid>/export')
def export_spectrum(rid):
    r = load('experiments', rid)
    data = spectrum(r)
    if data is None: fail('Upload a spectrum first.')
    fig = core.make_figure(data, r['peaks'], r['integrals'], integration_baseline_mode=r['baseline_mode'], integration_baseline_value=r['baseline_value'])
    fig.update_layout(title=text(r['name'] or r['id']))
    payload = fig.to_html(include_plotlyjs=True).encode()
    return send_file(io.BytesIO(payload), mimetype='text/html', as_attachment=True, download_name=rid+'_spectrum.html')

@app.get('/api/groups/<gid>/export')
def export_group(gid):
    g = load('groups', gid)
    rows = [r for r in all_rows('experiments') if r['group_id'] == gid]
    output = io.StringIO(newline='')
    fields = ['id','name','a','b','change','reference_id','result_type','yield_percent','conversion_basis','conversion_percent','status','is_mass_mg','product','notes','updated_at']
    writer = csv.DictWriter(output, fieldnames=fields); writer.writeheader()
    for r in rows:
        row = {k: r.get(k, '') for k in fields}
        for k, value in row.items():
            if isinstance(value,str) and value.startswith(('=','+','-','@')): row[k] = "'"+value
        writer.writerow(row)
    return send_file(io.BytesIO(output.getvalue().encode('utf-8-sig')), as_attachment=True,
                     mimetype='text/csv', download_name=(secure_filename(g['name']) or gid)+'.csv')

initialize()
if __name__ == '__main__':
    app.run(host='127.0.0.1', port=int(os.environ.get('NMR_PORT', '8051')), debug=False, threaded=True)
