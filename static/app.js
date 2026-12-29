'use strict';
const $ = id => document.getElementById(id);
const esc = v => String(v ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const labels = {unset:'Not recorded', yield:'Numerical yield', no_target:'No target product', no_conversion:'No conversion'};
const roles = {product:'Product', internal_standard:'Internal standard', starting:'Starting material', byproduct:'Byproduct', reference:'Reference', other:'Other'};
const fields = [
 ['condition_name','Condition set','text'],['solvent','Solvent','text'],['catalyst','Catalyst','text'],
 ['additive','Additive','text'],['temperature_C','Temperature / °C','number'],['time_h','Reaction time / h','number'],
 ['limiting_mmol','Limiting reagent / mmol','number'],['substrate_mmol','Charged substrate for conversion / mmol','number'],
 ['is_name','Internal standard','text'],['is_mw','IS molecular weight / g mol⁻¹','number'],
 ['is_h','Default IS proton count','number'],['is_purity','IS purity / fraction','number'],
 ['sample_basis','Sampling basis','select'],['notes','Condition notes','text']
];
const groupFields=[...fields,['crude_total_mass_mg','Default total crude mass / mg','number']];
const quantKeys=['limiting_mmol','substrate_mmol','is_name','is_mw','is_h','is_purity','sample_basis'];
let peakGain=1, verticalModel=null, verticalFigure=null, heightWork=null;
let lastViewMode='pan';
let calculatorOpen=false, savedFingerprint=null, leaveResolve=null;
let state={groups:[],records:[]}, groupId=null, record=null, analysis=null, computed=null, dirty=false,
    view='overview', previewSerial=0, loading=false, pendingClick=null, modalSubmit=null;
const group=()=>state.groups.find(g=>g.id===groupId);
const groupRecords=()=>state.records.filter(r=>r.group_id===groupId);
const format=n=>typeof n==='number'&&Number.isFinite(n)?Number(n.toPrecision(5)).toString():'—';
const formatPercent=(n,digits=3)=>typeof n==='number'&&Number.isFinite(n)?n.toFixed(digits)+'%':'—';
const value=id=>$(id).value===''?null:Number($(id).value);
const isPending=r=>r.status!=='complete'&&!(r.status==='imported'&&r.yield_percent!=null);
function resultLabel(r,digits=1){if(r.result_type==='unset')return 'Not recorded';if(r.status==='complete'&&r.result_type!=='yield')return labels[r.result_type];if(r.yield_percent!=null)return formatPercent(r.yield_percent,digits);return !r.spectrum?'Awaiting spectrum':r.result_type!=='yield'?labels[r.result_type]:'Draft';}
function notify(msg='',error=false){$('message').textContent=msg;$('message').classList.toggle('error',error);}
async function api(path,options={}){const opts={...options};if(opts.body&&!(opts.body instanceof FormData)){opts.headers={'Content-Type':'application/json',...opts.headers};opts.body=JSON.stringify(opts.body);}const res=await fetch(path,opts);const data=await res.json();if(!res.ok)throw new Error(data.error||'Request failed.');return data;}
const act=fn=>async event=>{try{await fn(event);}catch(e){notify(e.message,true);}};
function remember(){localStorage.setItem('nmr-workbench-selection',JSON.stringify({groupId,recordId:record?.id,view}));}
const editableKeys=['name','product','notes','change','result_type','conversion_basis','is_method','is_mass_mg','is_amount_mmol','settings','crude_total_mass_mg','crude_aliquot_mass_mg','integrals','peaks','ppm_offset','baseline_mode','baseline_value'];
function canonical(value){if(Array.isArray(value))return value.map(canonical);if(value&&typeof value==='object')return Object.fromEntries(Object.keys(value).sort().map(k=>[k,canonical(value[k])]));return value;}
function fingerprint(){collect();return JSON.stringify(canonical(Object.fromEntries(editableKeys.map(k=>[k,record[k]]))));}
function hasUnsavedChanges(){return !!record&&(savedFingerprint!==fingerprint()||!!computed&&(computed.nmr_yield_percent!==record.yield_percent||computed.conversion_percent!==record.conversion_percent));}
function updateSaveStatus(){const status=dirty?'Unsaved changes':'Saved';$('save-status').textContent=status;$('calculator-save-status').textContent=status;}
function markDirty(){computed=null;dirty=hasUnsavedChanges();updateSaveStatus();if(record)renderResult();}
async function canLeave(){if(!record)return true;dirty=hasUnsavedChanges();updateSaveStatus();if(!dirty)return true;if(leaveResolve)return false;$('leave-error').textContent='';$('leave-dialog').showModal();return new Promise(resolve=>{leaveResolve=resolve;});}
function finishLeave(allowed){$('leave-dialog').close();const resolve=leaveResolve;leaveResolve=null;resolve?.(allowed);}
$('leave-cancel').onclick=()=>finishLeave(false);
$('leave-dialog').oncancel=e=>{e.preventDefault();finishLeave(false);};
$('leave-discard').onclick=async()=>{try{await openRecord(record.id,true);finishLeave(true);}catch(e){$('leave-error').textContent=e.message;}};
$('leave-save').onclick=async()=>{const b=$('leave-save');b.disabled=true;try{await save(computed!==null||['no_target','no_conversion'].includes(record.result_type));finishLeave(true);}catch(e){$('leave-error').textContent=e.message;}finally{b.disabled=false;}};

async function refresh(){state=await api('/api/state');if(!state.groups.some(g=>g.id===groupId))groupId=state.groups[0]?.id;renderNav();}
function settingsHTML(s,prefix,selected=groupFields){return selected.map(([key,label,type])=>`<label>${esc(label)}${type==='select'?`<select id="${prefix}${key}"><option value="entire_crude" ${s[key]==='entire_crude'?'selected':''}>Entire crude</option><option value="weighed_aliquot" ${s[key]==='weighed_aliquot'?'selected':''}>Weighed aliquot</option></select>`:`<input id="${prefix}${key}" type="${type}" ${type==='number'?'step="any"':''} value="${esc(s[key]??'')}">`}</label>`).join('');}
function readSettings(prefix,selected=fields){const s={};for(const [key,,type]of selected)s[key]=type==='number'?value(prefix+key):$(prefix+key).value;return s;}
function renderNav(){
 $('groups').innerHTML=[['scope','Substrate scope'],['control','Control experiments']].map(([kind,name])=>`<div><div class="navlabel">${name}</div>${state.groups.filter(g=>g.kind===kind).map(g=>`<div class="group-row ${g.id===groupId?'active':''}"><button class="side" data-group="${g.id}"><span>${esc(g.name)}</span><span class="muted">${state.records.filter(r=>r.group_id===g.id).length}</span></button></div>`).join('')}</div>`).join('');
 $('pending-count').textContent=groupRecords().filter(isPending).length;
 $('overview').classList.toggle('active',view==='overview');$('pending').classList.toggle('active',view==='pending');
 $('csv-export').href='/api/groups/'+groupId+'/export';
}
function renderOverview(){
 calculatorOpen=false;document.body.classList.remove('calculator-page');$('detail').classList.remove('calculator-open');$('calculator-savebar').hidden=true;
 record=null;dirty=false;computed=null;analysis=null;$('detail').hidden=true;$('group-section').hidden=false;$('save-status').textContent='';
 const g=group();$('breadcrumb').textContent=(g.kind==='scope'?'Substrate scope':'Control experiments')+' / '+g.name;
 $('page-title').textContent=view==='pending'?'Pending experiments':g.kind==='scope'?'Scope matrix':'Control experiments';
 $('default-fields').innerHTML=settingsHTML(g.settings,'g-');
 $('group-actions').innerHTML=view==='pending'?'<button data-action="add-experiment">＋ Add experiment</button>':g.kind==='scope'?'<button data-action="axis-a">＋ Alkene A</button><button data-action="axis-b">＋ Diazonium B</button>':'<button data-action="add-control">＋ Add control</button>';
 $('group-description').textContent=view==='pending'?'Add an experiment to upload and preview a spectrum. Substrates are optional.':g.kind==='scope'?'Rows: alkene A / Columns: diazonium B':'Select a control to view its spectrum and result.';
 const list=groupRecords();
 if(view==='pending')$('overview-content').innerHTML=list.filter(isPending).map(r=>`<button class="queue" data-record="${r.id}"><span>${esc(r.name||r.a+' × '+r.b)}<br><span class="muted">${esc(r.id)}</span></span><span>${esc(resultLabel(r))} →</span></button>`).join('')||'<div class="empty-state">No pending experiments.</div>';
 else if(g.kind==='control')$('overview-content').innerHTML='<div class="controlgrid">'+list.map((r,i)=>`<button class="controlcard ${r.baseline?'baseline':''}" data-record="${r.id}"><span class="cardtop"><span>${esc(r.name||'Control experiment')}</span>${r.baseline?'<span class="muted">Reference</span>':''}</span><strong>${esc(resultLabel(r))}</strong><span class="cardfoot"><span>${'C'+String(i+1).padStart(3,'0')}</span><span>Open →</span></span></button>`).join('')+'</div>';
 else $('overview-content').innerHTML='<div class="tablewrap"><table class="matrix"><thead><tr><th>Alkene A ↓<br><span class="muted">Diazonium B →</span></th>'+g.axes_b.map(b=>'<th>'+axisHeading('b',b)+'</th>').join('')+'</tr></thead><tbody>'+g.axes_a.map(a=>'<tr><th>'+axisHeading('a',a)+'</th>'+g.axes_b.map(b=>{const pairs=list.filter(r=>r.a===a&&r.b===b);return `<td><button class="${pairs.length?'':'empty'}" data-pair-a="${esc(a)}" data-pair-b="${esc(b)}"><strong>${pairs.length?esc(resultLabel(pairs.at(-1))):'＋ Not run'}</strong><span class="muted">${pairs.length>1?pairs.length+' experiments':pairs.length?'Open →':'New experiment'}</span></button></td>`;}).join('')+'</tr>').join('')+'</tbody></table></div><p class="hint">Repeats are separate records. Not run is different from 0% yield.</p>';
 if(view==='overview'&&g.kind==='scope'){const independent=list.filter(r=>r.standalone);if(independent.length)$('overview-content').innerHTML+='<h3 class="bottom">Independent experiments</h3>'+independent.map(r=>`<button class="queue" data-record="${r.id}"><span>${esc(r.name||'Untitled experiment')}<br><span class="muted">${esc(r.id)}</span></span><span>${esc(resultLabel(r))} →</span></button>`).join('');}
 renderNav();remember();
}
function modal(title,markup,submit){$('modal-title').textContent=title;$('modal-fields').innerHTML=markup;$('modal-error').textContent='';modalSubmit=submit;$('modal').showModal();}
function textField(id,label,initial=''){return `<label>${esc(label)}<input id="${id}" value="${esc(initial)}" required></label>`;}
function updateGroupLabels(){
 const g=group();if(!g)return;
 // Keep current experiment inputs and unsaved group defaults in place.
 $('breadcrumb').textContent=record?g.name+' / '+record.id:(g.kind==='scope'?'Substrate scope':'Control experiments')+' / '+g.name;
 $('defaults-note').textContent='Defaults: '+g.name+' · Actual IS amount is entered for each sample.';
}
function openEditGroups(){
 const targets=state.groups.map(g=>({...g}));
 const markup=[['scope','Substrate scope'],['control','Control experiments']].map(([kind,label])=>{
  const entries=targets.map((g,i)=>({g,i})).filter(({g})=>g.kind===kind);
  if(!entries.length)return '';
  return `<section class="group-name-section"><h3>${label}</h3>`+entries.map(({g,i})=>`<label><input id="m-group-${i}" value="${esc(g.name)}" required maxlength="100" aria-label="Group name: ${esc(g.name)}"></label>`).join('')+'</section>';
 }).join('');
 modal('Edit group names',markup,async()=>{
  const names=targets.map((g,i)=>$('m-group-'+i).value.trim());
  if(names.some(name=>!name))throw new Error('Every group needs a name.');
  let saved=0;
  for(let i=0;i<targets.length;i++){
   const target=targets[i];if(names[i]===target.name)continue;
   try{
    const updated=await api('/api/groups/'+target.id,{method:'PUT',body:{name:names[i],revision:target.revision}});
    targets[i]=updated;state.groups=state.groups.map(g=>g.id===updated.id?updated:g);
    saved++;renderNav();updateGroupLabels();
   }catch(e){throw new Error((saved?`${saved} group(s) saved. `:'')+`Could not save “${target.name}”: ${e.message}`);}
  }
  if(saved)notify('Group names saved.');
 });
}
$('edit-groups').onclick=openEditGroups;
function openNewGroup(){modal('New experiment group',textField('m-name','Group name')+'<label>Type<select id="m-kind"><option value="scope">Substrate scope</option><option value="control">Control experiments</option></select></label>'+textField('m-a','Initial alkene A','Alkene A')+textField('m-b','Initial diazonium B','Diazonium B'),async()=>{const g=await api('/api/groups',{method:'POST',body:{name:$('m-name').value,kind:$('m-kind').value,a:$('m-a').value,b:$('m-b').value}});groupId=g.id;view='overview';await refresh();renderOverview();});}
function axisHeading(axis,name){return `<span>${esc(name)}</span><button class="axis-edit" data-edit-axis="${axis}" data-axis-name="${esc(name)}" aria-label="Edit ${axis==='a'?'alkene':'diazonium'} ${esc(name)}">Edit</button>`;}
function renderPair(){$('pair').hidden=!!record.standalone;if(record.standalone){$('pair').innerHTML='';return;}$('pair').innerHTML=['a','b'].map(axis=>`<div><div class="bar"><span class="muted">${axis==='a'?'Alkene A':'Diazonium B'}</span><button class="axis-edit" data-edit-axis="${axis}" data-axis-name="${esc(record[axis])}" aria-label="Edit ${axis==='a'?'alkene':'diazonium'} name">Edit</button></div><p>${esc(record[axis])}</p></div>`).join('');}
function editSubstrate(axis,old){const current=record?.id;modal(axis==='a'?'Edit alkene A':'Edit diazonium B',textField('m-name','Substrate name',old)+'<p class="hint">Renames this substrate throughout the current group, including existing experiments. Spectra and yields stay attached. To add a different substrate, add a new row or column.</p>',async()=>{const name=$('m-name').value.trim();await api('/api/groups/'+groupId+'/rename-substrate',{method:'POST',body:{axis,old,name,revision:group().revision,...(current?{record_id:current,record_revision:record.revision}:{})}});await refresh();if(current){const saved=state.records.find(r=>r.id===current);record.a=saved.a;record.b=saved.b;record.revision=saved.revision;renderPair();}else renderOverview();notify('Substrate name updated throughout this group.');});}
$('pair').onclick=act(e=>{const b=e.target.closest('[data-edit-axis]');if(b)editSubstrate(b.dataset.editAxis,b.dataset.axisName);});
function openAxis(axis){modal(axis==='a'?'Add alkene A':'Add diazonium B',textField('m-name','Substrate name'),async()=>{await api('/api/groups/'+groupId,{method:'PUT',body:{axis,value:$('m-name').value,revision:group().revision}});await refresh();renderOverview();});}
async function addIndependentExperiment(){const r=await api('/api/experiments',{method:'POST',body:{group_id:groupId,standalone:true}});await refresh();await openRecord(r.id,true);notify('Experiment created. Upload a spectrum to preview; a yield is optional.');}
function openControl(){const candidates=groupRecords();modal('Add control',textField('m-name','Control name')+'<label>Reference experiment<select id="m-reference">'+candidates.map(r=>`<option value="${r.id}">${esc(r.name||r.id)}</option>`).join('')+'</select></label>'+textField('m-change','Change from standard conditions'),async()=>{const r=await api('/api/experiments',{method:'POST',body:{group_id:groupId,reference_id:$('m-reference').value,name:$('m-name').value,change:$('m-change').value}});await refresh();await openRecord(r.id,true);});}
async function openPair(a,b){const list=groupRecords().filter(r=>r.a===a&&r.b===b);if(list.length===1)return openRecord(list[0].id);if(list.length>1){modal('Choose experiment','<label>Experiment<select id="m-record">'+list.map(r=>`<option value="${r.id}">${esc(r.name||r.id)} · ${esc(resultLabel(r))}</option>`).join('')+'</select></label>',()=>openRecord($('m-record').value));return;}const r=await api('/api/experiments',{method:'POST',body:{group_id:groupId,a,b}});await refresh();await openRecord(r.id,true);}
async function openRecord(id,skipCheck=false){if(!skipCheck&&!await canLeave())return;loading=true;previewSerial++;const data=await api('/api/experiments/'+id);record=data.record;groupId=record.group_id;analysis=data;computed=null;dirty=false;view='detail';pendingClick=null;calculatorOpen=false;
 $('group-section').hidden=true;$('detail').hidden=false;$('breadcrumb').textContent=group().name+' / '+record.id;$('page-title').textContent='Spectrum & quantification';
 renderPair();
 $('record-name').value=record.name;$('product').value=record.product;$('notes').value=record.notes;
 $('result-type').value=record.result_type;$('conversion-basis').value=record.conversion_basis;
 $('is-method').value=record.is_method;$('is-mass').value=record.is_mass_mg??'';$('is-mmol').value=record.is_amount_mmol??'';
 $('limiting').value=record.settings.limiting_mmol??'';$('crude-total').value=record.crude_total_mass_mg??'';$('crude-aliquot').value=record.crude_aliquot_mass_mg??'';
 renderRecordSettings(record.settings);$('record-change').value=record.change;
 $('baseline-mode').value=record.baseline_mode;$('baseline-value').value=record.baseline_value;syncBaselineInput();$('ppm-offset').value=record.ppm_offset;
 $('spectrum-name').textContent=record.spectrum?.name||'No spectrum uploaded';$('change-description').textContent=record.change;
 $('original-download').hidden=!record.spectrum;$('original-download').href='/api/experiments/'+id+'/original';
 $('import-notice').hidden=!record.legacy;$('import-notice').textContent=record.notes;
 $('detail-status').textContent=record.id+' · '+record.status;$('save-status').textContent='Saved';
 $('plot-mode').value='zoom';peakGain=1;syncHeightControls();$('range-from').value='';$('range-to').value='';
 savedFingerprint=fingerprint();updateSaveStatus();setCalculator(false);renderResult();renderIntegrals();renderNav();syncPlotMode();await drawPlot(data.figure,false);loading=false;remember();window.scrollTo({top:0,behavior:'instant'});
 if(data.record.load_warning)notify(data.record.load_warning,true);else notify(data.load_note||'');
}
function collect(){if(!record)return;record.name=$('record-name').value;record.product=$('product').value;record.notes=$('notes').value;record.change=$('record-change').value;record.result_type=$('result-type').value;record.conversion_basis=$('conversion-basis').value;record.is_method=$('is-method').value;record.is_mass_mg=value('is-mass');record.is_amount_mmol=value('is-mmol');record.settings={...record.settings,...readSettings('r-')};record.settings.limiting_mmol=value('limiting');record.crude_total_mass_mg=value('crude-total');record.crude_aliquot_mass_mg=value('crude-aliquot');}
function renderResult(){if(!record)return;const mode=$('result-type').value;const shownYield=computed?.nmr_yield_percent??(!dirty?record.yield_percent:null);$('result-summary').textContent=mode==='yield'?(shownYield!=null?formatPercent(shownYield):'Numerical yield'):labels[mode];$('numeric-inputs').hidden=mode!=='yield';$('conversion-basis-wrap').hidden=mode!=='no_conversion';$('is-mass-wrap').hidden=$('is-method').value!=='mass';$('is-mmol-wrap').hidden=$('is-method').value!=='mmol';$('save-result').textContent=mode==='unset'?'Save experiment & return':'Save result & return';if(mode==='unset')$('result').innerHTML='<span class="muted">No yield result recorded. You can save this experiment and add a result later.</span>';else if(mode!=='yield')$('result').innerHTML='<strong>'+labels[mode]+'</strong><span class="muted">Qualitative result</span>';else{const y=computed?.nmr_yield_percent??(!dirty?record.yield_percent:null);$('result').innerHTML=y!=null?'<span class="muted">NMR yield</span><strong>'+formatPercent(y)+'</strong>':'<span class="muted">Choose integration regions and enter the sample amounts.</span>';const c=computed?.conversion_percent;if(c!=null)$('result').innerHTML+='<span class="muted">Conversion: '+formatPercent(c)+'</span>';}}
function renderRecordSettings(s){$('record-settings').innerHTML=settingsHTML(s,'r-',fields.filter(f=>!quantKeys.includes(f[0])));$('calculator-settings').innerHTML=settingsHTML(s,'r-',['is_name','is_mw','is_purity','is_h','sample_basis','substrate_mmol','limiting_mmol'].map(key=>fields.find(f=>f[0]===key)));renderAliquot();}
function renderAliquot(){const show=$('r-sample_basis')?.value==='weighed_aliquot';$('aliquot-fields').hidden=!show;$('aliquot-hint').hidden=!show;}
function setCalculator(open){calculatorOpen=open;document.body.classList.toggle('calculator-page',open);$('calculator-savebar').hidden=!open;$('detail').classList.toggle('calculator-open',open);$('calculator-heading').hidden=!open;$('calculator-panel').hidden=!open;$('experiment-panel').hidden=open;$('experiment-settings').hidden=open;$('page-title').textContent=open?'NMR yield calculator':'Spectrum & quantification';if(open)$('defaults-note').textContent='Defaults: '+group().name+' · Actual IS amount is entered for each sample.';requestAnimationFrame(()=>{if($('spectrum').data)Plotly.Plots.resize($('spectrum'));});}
$('choose-yield').onclick=()=>$('yield-dialog').showModal();
$('close-yield').onclick=()=>$('yield-dialog').close();
$('yield-dialog').onclick=e=>{const button=e.target.closest('[data-result]');if(!button)return;const next=button.dataset.result;if($('result-type').value!==next){$('result-type').value=next;markDirty();}renderResult();$('yield-dialog').close();setCalculator(next==='yield');window.scrollTo({top:0,behavior:'instant'});};
$('back-experiment').onclick=act(async()=>{if(!await canLeave())return;setCalculator(false);renderResult();window.scrollTo({top:0,behavior:'instant'});});
$('calculation-defaults').onclick=()=>{$('defaults-error').textContent='';$('defaults-dialog').showModal();};
$('close-defaults').onclick=()=>$('defaults-dialog').close();
$('save-calc-defaults').onclick=async()=>{try{collect();const settings={...group().settings};for(const key of quantKeys)settings[key]=record.settings[key];settings.crude_total_mass_mg=record.crude_total_mass_mg;await api('/api/groups/'+groupId,{method:'PUT',body:{settings,revision:group().revision}});await refresh();$('defaults-dialog').close();notify('Calculation defaults saved for new experiments in '+group().name+'.');}catch(e){$('defaults-error').textContent=e.message;}};
$('calculator-settings').addEventListener('input',e=>{if(e.target.id==='r-limiting_mmol')$('limiting').value=e.target.value;renderAliquot();});
$('save-yield').onclick=()=>saveResultWithConfirmation();
$('save-calculator-draft').onclick=act(()=>save(false));
function renderIntegrals(){const rows=analysis?.integral_rows||[];$('integrals').innerHTML=record.integrals.map((it,i)=>`<tr><td><select data-int="${i}" data-field="role">${Object.entries(roles).map(([v,label])=>`<option value="${v}" ${v===it.role?'selected':''}>${label}</option>`).join('')}</select></td><td><input aria-label="Region ${i+1} start" type="number" step="0.0001" data-int="${i}" data-field="x1" value="${it.x1}"></td><td><input aria-label="Region ${i+1} end" type="number" step="0.0001" data-int="${i}" data-field="x2" value="${it.x2}"></td><td><input aria-label="Region ${i+1} proton count" type="number" min="1" step="1" data-int="${i}" data-field="h_count" value="${it.h_count??''}"></td><td>${format(rows[i]?.area!=null&&it.h_count?rows[i].area/it.h_count:null)}</td><td><button data-remove="${i}" aria-label="Remove region ${i+1}">×</button></td></tr>`).join('')||'<tr><td colspan="6" class="muted">No regions selected.</td></tr>';}
function plotValues(value){
 if(Array.isArray(value)||ArrayBuffer.isView(value))return Array.from(value);
 if(!value?.bdata)return [];
 const constructors={f8:Float64Array,f4:Float32Array,i4:Int32Array,u4:Uint32Array,i2:Int16Array,u2:Uint16Array,i1:Int8Array,u1:Uint8Array};
 const Type=constructors[value.dtype];if(!Type)return [];
 const raw=Uint8Array.from(atob(value.bdata),c=>c.charCodeAt(0));return Array.from(new Type(raw.buffer));
}
function spectrumScale(figure){
 const trace=figure.data?.find(t=>t.name==='Spectrum')||figure.data?.[0];
 const ys=plotValues(trace?.y),xs=plotValues(trace?.x),finite=ys.filter(Number.isFinite).sort((a,b)=>a-b);
 if(!finite.length)return {baseline:0,amplitude:1,x:xs,y:ys};
 const mid=Math.floor(finite.length/2),baseline=finite.length%2?finite[mid]:(finite[mid-1]+finite[mid])/2;
 const amplitude=Math.max(finite.at(-1)-baseline,(baseline-finite[0])/.22,1e-12);
 return {baseline,amplitude,x:xs,y:ys};
}
function heightLayout(gain){
 const {baseline,amplitude}=verticalModel||{baseline:0,amplitude:1},a=amplitude/gain;
 const patch={'yaxis.range':[baseline-.22*a,baseline+1.05*a],'yaxis.autorange':false,'yaxis.fixedrange':true,'xaxis.anchor':'free','xaxis.position':0,'xaxis.side':'bottom'};
 if(verticalFigure?.shapes)patch.shapes=verticalFigure.shapes.map(s=>s.type==='line'&&s.line?.color==='royalblue'&&s.x0===s.x1?{...s,y0:baseline-.155*a}:s);
 if(verticalFigure?.annotations)patch.annotations=verticalFigure.annotations.map(a=>a.font?.color==='royalblue'?{...a,yref:'paper',y:.12}:a);
 return patch;
}
function syncHeightControls(keepTyped=false){$('height').value=Math.log2(peakGain);if(!keepTyped)$('height-factor').value=Number(peakGain.toPrecision(4));}
function setPeakHeight(value,keepTyped=false){
 const n=Number(value);if(!Number.isFinite(n)||n<=0){syncHeightControls();return Promise.resolve();}
 peakGain=Math.max(.25,Math.min(1024,n));syncHeightControls(keepTyped);
 if(!heightWork)heightWork=(async()=>{let applied;do{applied=peakGain;await Plotly.relayout($('spectrum'),heightLayout(applied));}while(applied!==peakGain);})().finally(()=>{heightWork=null;});
 return heightWork;
}
function fitVisibleHeight(){
 if(!verticalModel?.y.length)return Promise.resolve();const range=$('spectrum').layout?.xaxis?.range;if(!range)return setPeakHeight(1);
 const lo=Math.min(...range),hi=Math.max(...range);let needed=0;
 verticalModel.y.forEach((y,i)=>{const x=verticalModel.x[i];if(x>=lo&&x<=hi&&Number.isFinite(y)){const delta=y-verticalModel.baseline;needed=Math.max(needed,delta,-delta/.22);}});
 return setPeakHeight(needed>0?verticalModel.amplitude/needed:1);
}
function hideIntegrationCursor(){$('integration-cursor').hidden=true;}
function moveIntegrationCursor(event){
 const cursor=$('integration-cursor'),graph=$('spectrum');
 if(!['integrate','peak'].includes($('plot-mode').value)||!record?.spectrum||$('region-dialog').open){hideIntegrationCursor();return;}
 const plot=graph.querySelector('.nsewdrag');if(!plot){hideIntegrationCursor();return;}
 const bounds=plot.getBoundingClientRect(),outer=graph.getBoundingClientRect();
 if(event.clientX<bounds.left||event.clientX>bounds.right||event.clientY<bounds.top||event.clientY>bounds.bottom){hideIntegrationCursor();return;}
 cursor.style.left=(event.clientX-outer.left)+'px';
 cursor.style.top=(bounds.top-outer.top)+'px';
 cursor.style.height=bounds.height+'px';cursor.hidden=false;
}
$('spectrum').addEventListener('pointermove',moveIntegrationCursor);
$('spectrum').addEventListener('pointerleave',hideIntegrationCursor);
$('spectrum').addEventListener('pointercancel',hideIntegrationCursor);
// Plotly's drag overlay can receive pointer events outside the graph element.
document.addEventListener('pointermove',e=>{if($('plot-mode').value==='peak')moveIntegrationCursor(e);},true);
function plotDragMode(mode){return ['peak','integrate'].includes(mode)?'select':mode==='pan'?'pan':'zoom';}
function highestPeakInRange(a,b){
 if(!Number.isFinite(a)||!Number.isFinite(b)||a===b||!verticalModel)return null;
 const lo=Math.min(a,b),hi=Math.max(a,b),{x,y}=verticalModel;let best=null;
 for(let i=0;i<x.length;i++){
  if(!Number.isFinite(x[i])||!Number.isFinite(y[i])||x[i]<lo||x[i]>hi)continue;
  if(!best||y[i]>best.y)best={x:x[i],y:y[i]};
 }
 return best;
}
async function pickPeakRange(a,b){
 if(!record?.spectrum||$('plot-mode').value!=='peak')return;
 const peak=highestPeakInRange(a,b);hideIntegrationCursor();
 await Plotly.relayout($('spectrum'),{selections:[]});
 if(!peak){notify('No spectrum points in this region. Drag across a wider region.');return;}
 if(record.peaks.some(p=>p.x===peak.x))return;
 const current=record,previousCalculation=computed;current.peaks.push(peak);markDirty();
 try{await preview();}catch(err){if(record===current){current.peaks=current.peaks.filter(p=>p!==peak);computed=previousCalculation;dirty=hasUnsavedChanges();updateSaveStatus();renderResult();}throw err;}
}
async function drawPlot(figure,keep=true){hideIntegrationCursor();figure=structuredClone(figure);const graph=$('spectrum');
 for(const trace of figure.data||[]){if(trace.name==='Picked peaks'){trace.type='scatter';trace.textposition='bottom right';}}
 if(keep&&graph.layout?.xaxis?.range)figure.layout.xaxis.range=[...graph.layout.xaxis.range];
 verticalModel=spectrumScale(figure);verticalFigure={shapes:figure.layout.shapes,annotations:figure.layout.annotations};
 const height=heightLayout(peakGain);figure.layout.yaxis={...figure.layout.yaxis,range:height['yaxis.range'],autorange:false,fixedrange:true};
 figure.layout.xaxis={...figure.layout.xaxis,anchor:'free',position:0,side:'bottom',automargin:true};
 if(height.shapes)figure.layout.shapes=height.shapes;if(height.annotations)figure.layout.annotations=height.annotations;
 figure.layout.selectdirection='h';figure.layout.dragmode=plotDragMode($('plot-mode').value);
 await Plotly.react(graph,figure.data,figure.layout,{responsive:true,scrollZoom:true,doubleClick:false,displaylogo:false,modeBarButtonsToRemove:['lasso2d','select2d','autoScale2d','resetScale2d'],toImageButtonOptions:{format:'png',filename:record.id}});if(graph.removeAllListeners){graph.removeAllListeners('plotly_selected');graph.removeAllListeners('plotly_click');}graph.on('plotly_selected',act(async evt=>{if(!evt?.range?.x)return;const[a,b]=evt.range.x;if($('plot-mode').value==='peak')return pickPeakRange(a,b);if($('plot-mode').value!=='integrate')return;$('range-from').value=a.toFixed(5);$('range-to').value=b.toFixed(5);pendingClick=null;openRegionDialog();}));graph.on('plotly_click',act(async evt=>{const p=evt.points?.[0];if(!p||!record)return;if($('plot-mode').value==='integrate'){if(pendingClick===null){pendingClick=p.x;$('range-from').value=p.x.toFixed(5);notify('Select the second boundary, or drag across the region.');}else{$('range-to').value=p.x.toFixed(5);pendingClick=null;openRegionDialog();}}}));}
function syncBaselineInput(){$('baseline-value').readOnly=$('baseline-mode').value!=='fixed';if($('baseline-mode').value==='as_imported')$('baseline-value').value=0;}
$('baseline-mode').onchange=syncBaselineInput;
async function preview(){collect();const serial=++previewSerial;const id=record.id;const data=await api('/api/experiments/'+id+'/preview',{method:'POST',body:record});if(serial!==previewSerial||record?.id!==id)return;analysis=data;if((record.baseline_mode.startsWith('global_lowest_')||record.baseline_mode==='as_imported')&&data.baseline_value!=null){record.baseline_value=data.baseline_value;if($('baseline-mode').value===record.baseline_mode)$('baseline-value').value=data.baseline_value;}renderIntegrals();await drawPlot(data.figure);}
async function save(finalize,returnToOverview=false){collect();if(record.result_type==='unset')finalize=false;const saved=await api('/api/experiments/'+record.id,{method:'PUT',body:{...record,finalize}});record=saved;savedFingerprint=fingerprint();dirty=false;computed=null;await refresh();updateSaveStatus();if(returnToOverview){view='overview';renderOverview();}else{$('detail-status').textContent=record.id+' · '+record.status;renderResult();}notify(saved.result_type==='unset'?'Experiment saved.':finalize?'Result saved.':'Draft saved.');return saved;}
async function saveResultWithConfirmation(returnToOverview=false){
 if($('save-yield').disabled||$('save-result').disabled)return;
 $('save-yield').disabled=true;$('save-result').disabled=true;
 try{
  const saved=await save(true,returnToOverview);
  $('save-confirmation-title').textContent=saved.result_type==='unset'?'Experiment saved successfully.':'Result saved successfully.';
  $('save-confirmation-message').textContent=(saved.name||saved.id)+' · '+resultLabel(saved,3)+' · Saved on this Mac.';
 }catch(e){
  $('save-confirmation-title').textContent='Could not save result';
  $('save-confirmation-message').textContent=e.message;
 }finally{
  $('save-yield').disabled=false;$('save-result').disabled=false;
 }
 $('save-confirmation').showModal();
}
$('save-confirmation-ok').onclick=()=>$('save-confirmation').close();

$('groups').onclick=act(async e=>{const button=e.target.closest('[data-group]');if(!button||!await canLeave())return;groupId=button.dataset.group;view='overview';await refresh();renderOverview();notify();});
$('overview-content').onclick=act(async e=>{const edit=e.target.closest('[data-edit-axis]');if(edit)return editSubstrate(edit.dataset.editAxis,edit.dataset.axisName);const r=e.target.closest('[data-record]');if(r)return openRecord(r.dataset.record);const p=e.target.closest('[data-pair-a]');if(p)return openPair(p.dataset.pairA,p.dataset.pairB);});
$('group-actions').onclick=act(async e=>{const a=e.target.closest('[data-action]')?.dataset.action;if(a==='add-experiment'){const button=e.target.closest('[data-action]');button.disabled=true;try{await addIndependentExperiment();}finally{button.disabled=false;}return;}if(a==='axis-a')openAxis('a');if(a==='axis-b')openAxis('b');if(a==='add-control')openControl();});
$('new-group').onclick=act(async()=>{if(await canLeave())openNewGroup();});
for(const [id,next]of[['overview','overview'],['pending','pending'],['back','overview']])$(id).onclick=act(async()=>{if(!await canLeave())return;view=next;await refresh();renderOverview();notify();});
$('defaults-form').onsubmit=act(async e=>{e.preventDefault();await api('/api/groups/'+groupId,{method:'PUT',body:{settings:readSettings('g-',groupFields),revision:group().revision}});await refresh();notify('Defaults saved for new experiments.');});
$('modal-form').onsubmit=async e=>{e.preventDefault();const b=e.submitter;b.disabled=true;try{await modalSubmit();$('modal').close();}catch(err){$('modal-error').textContent=err.message;}finally{b.disabled=false;}};
for(const id of ['close-modal','cancel-modal'])$(id).onclick=()=>$('modal').close();
$('detail').addEventListener('input',e=>{if(loading||e.target.closest('.range-form')||['height','height-factor','plot-mode','ppm-offset','baseline-value','baseline-mode'].includes(e.target.id))return;markDirty();});
for(const id of ['result-type','is-method'])$(id).onchange=()=>{markDirty();renderResult();};
$('record-settings').addEventListener('input',e=>{if(e.target.id==='r-limiting_mmol')$('limiting').value=e.target.value;});
$('limiting').oninput=()=>{if($('r-limiting_mmol'))$('r-limiting_mmol').value=$('limiting').value;};
$('range-role').onchange=()=>{$('range-h').value=$('range-role').value==='internal_standard'?(record?.settings.is_h||9):1;};
function openRegionDialog(){
 hideIntegrationCursor();
 $('region-error').textContent='';if(!$('region-dialog').open)$('region-dialog').showModal();
}
async function cancelRegion(){pendingClick=null;$('region-dialog').close();await Plotly.relayout($('spectrum'),{selections:[]});}
$('manual-region').onclick=()=>{pendingClick=null;$('range-from').value='';$('range-to').value='';openRegionDialog();};
$('close-region').onclick=act(cancelRegion);$('cancel-region').onclick=act(cancelRegion);
$('region-dialog').oncancel=act(async e=>{e.preventDefault();await cancelRegion();});
$('add-range').onclick=async()=>{
 const button=$('add-range');if(button.disabled)return;button.disabled=true;$('region-error').textContent='';
 try{
  if(!record?.spectrum)throw new Error('Upload a spectrum first.');
  const x1=value('range-from'),x2=value('range-to'),h=value('range-h');
  if(x1===null||x2===null||!Number.isFinite(x1)||!Number.isFinite(x2)||x1===x2)throw new Error('Choose two different ppm boundaries.');
  if(!Number.isInteger(h)||h<=0)throw new Error('Enter a positive whole number for H count.');
  const previousComputed=computed,previousDirty=dirty;
  record.integrals.push({x1,x2,role:$('range-role').value,h_count:h,compound_id:'',notes:''});markDirty();
  try{await preview();}catch(e){record.integrals.pop();computed=previousComputed;dirty=previousDirty;updateSaveStatus();renderIntegrals();renderResult();throw e;}
  pendingClick=null;$('region-dialog').close();
  await Plotly.relayout($('spectrum'),{selections:[]});
  const message='Integration region added. Its area is shown in the table below the spectrum.';
  $('plot-hint').textContent=message;notify(message);
  if(record.integrals.length===1){$('range-role').value='internal_standard';$('range-h').value=record.settings.is_h||9;}
 }catch(e){$('region-error').textContent=e.message;}finally{button.disabled=false;}
};
$('integrals').onchange=act(async e=>{const i=e.target.dataset.int,key=e.target.dataset.field;if(i===undefined)return;const old={...record.integrals[i]};record.integrals[i][key]=key==='role'?e.target.value:e.target.value===''?null:Number(e.target.value);markDirty();try{await preview();}catch(err){record.integrals[i]=old;renderIntegrals();throw err;}});
$('integrals').onclick=act(async e=>{const b=e.target.closest('[data-remove]');if(!b)return;record.integrals.splice(Number(b.dataset.remove),1);markDirty();await preview();});
function syncPlotMode(){hideIntegrationCursor();const mode=$('plot-mode').value;document.querySelectorAll('[data-mode]').forEach(b=>{b.classList.toggle('active',b.dataset.mode===mode);b.setAttribute('aria-pressed',String(b.dataset.mode===mode));});$('plot-hint').textContent=mode==='integrate'?'Drag across a region, or click two boundaries. A dialog will confirm the role and H count.':mode==='peak'?'Drag across a region to label its highest point. The vertical line follows your pointer. Click Pick peaks again to return to view controls.':'Drag to '+mode+'. Scroll to zoom.';}
async function choosePlotMode(mode){pendingClick=null;if(mode==='pan'||mode==='zoom')lastViewMode=mode;$('plot-mode').value=mode;syncPlotMode();await Plotly.relayout($('spectrum'),{dragmode:plotDragMode(mode),selections:[]});}
$('plot-mode').onchange=act(()=>choosePlotMode($('plot-mode').value));
document.querySelectorAll('[data-mode]').forEach(b=>b.onclick=act(()=>choosePlotMode($('plot-mode').value===b.dataset.mode?lastViewMode:b.dataset.mode)));

async function resetSpectrumView(){
 if(heightWork)await heightWork;
 peakGain=1;syncHeightControls();
 let lo=Infinity,hi=-Infinity;
 for(const x of verticalModel?.x||[]){if(Number.isFinite(x)){lo=Math.min(lo,x);hi=Math.max(hi,x);}}
 const range=lo<hi?[hi,lo]:analysis?.figure?.layout?.xaxis?.range;
 // An explicit relayout overrides Plotly's retained UI zoom. React alone does not.
 const patch={...heightLayout(1),selections:[]};
 if(range){patch['xaxis.range']=[...range];patch['xaxis.autorange']=false;}
 await Plotly.relayout($('spectrum'),patch);
}
$('reset-view').onclick=act(resetSpectrumView);
$('height').oninput=act(()=>setPeakHeight(2**Number($('height').value)));
$('height-factor').oninput=act(()=>{const n=Number($('height-factor').value);if(Number.isFinite(n)&&n>=.25&&n<=1024)return setPeakHeight(n,true);});
$('height-factor').onchange=act(()=>setPeakHeight($('height-factor').value));
$('height-down').onclick=act(()=>setPeakHeight(peakGain/2));
$('height-up').onclick=act(()=>setPeakHeight(peakGain*2));
$('height-reset').onclick=act(()=>setPeakHeight(1));
$('height-fit').onclick=act(fitVisibleHeight);
$('undo-peak').onclick=act(async()=>{if(!record.peaks.length)return;record.peaks.pop();markDirty();await preview();});
$('clear-regions').onclick=act(async()=>{if(!confirm('Remove all integration regions from this draft?'))return;record.integrals=[];markDirty();await preview();});
$('apply-spectrum').onclick=act(async()=>{const newOffset=value('ppm-offset')||0,delta=newOffset-record.ppm_offset;const old=JSON.parse(JSON.stringify(record));record.ppm_offset=newOffset;for(const r of record.integrals){r.x1-=delta;r.x2-=delta;}for(const p of record.peaks)p.x-=delta;record.baseline_mode=$('baseline-mode').value;record.baseline_value=value('baseline-value')||0;markDirty();try{await preview();}catch(e){record=old;throw e;}});
$('calculate').onclick=act(async()=>{collect();const data=await api('/api/experiments/'+record.id+'/calculate',{method:'POST',body:record});computed=data.calculation;dirty=hasUnsavedChanges();updateSaveStatus();renderResult();notify('Calculated from the full-resolution spectrum. Save result to keep it.');});
$('save-draft').onclick=act(()=>save(false));$('save-result').onclick=()=>saveResultWithConfirmation(true);
$('upload').onclick=()=>$('spectrum-file').click();
$('spectrum-file').onchange=act(async()=>{const file=$('spectrum-file').files[0];if(!file)return;if(record.spectrum&&!confirm('Replace this spectrum? Existing integration regions will be cleared. The previous raw file is retained.'))return;const reopenCalculator=calculatorOpen;await save(false);const data=new FormData();data.append('file',file);data.append('revision',record.revision);await api('/api/experiments/'+record.id+'/spectrum',{method:'POST',body:data});await refresh();await openRecord(record.id,true);setCalculator(reopenCalculator);$('spectrum-file').value='';notify('Spectrum uploaded and saved to this experiment.');});
$('repeat').onclick=act(async()=>{if(dirty)await save(false);const r=await api('/api/experiments',{method:'POST',body:{group_id:groupId,reference_id:record.id,name:(record.name||record.a+' × '+record.b)+' · repeat',change:record.change}});await refresh();await openRecord(r.id,true);notify('New repeat created. Conditions copied; sample mass, spectrum and results start empty.');});
$('use-defaults').onclick=()=>{collect();record.crude_total_mass_mg=group().settings.crude_total_mass_mg??null;record.settings.crude_total_mass_mg=record.crude_total_mass_mg;$('crude-total').value=record.crude_total_mass_mg??'';for(const key of quantKeys)record.settings[key]=group().settings[key];renderRecordSettings(record.settings);$('limiting').value=record.settings.limiting_mmol??'';if($('range-role').value==='internal_standard')$('range-h').value=record.settings.is_h||9;markDirty();$('defaults-dialog').close();notify('Group calculation defaults applied. Total crude mass default applied. Actual IS mass, aliquot mass and integration regions retained.');};
$('spectrum-export').onclick=act(async()=>{if(dirty)await save(false);if(!record.spectrum)throw new Error('Upload a spectrum first.');window.location.href='/api/experiments/'+record.id+'/export';});
window.addEventListener('beforeunload',e=>{if(dirty){e.preventDefault();e.returnValue='';}});
window.addEventListener('resize',()=>{if(record&&$('spectrum').data)Plotly.Plots.resize($('spectrum'));});
(async()=>{try{let selected;try{selected=JSON.parse(localStorage.getItem('nmr-workbench-selection'));}catch{}groupId=selected?.groupId;await refresh();if(selected?.view==='detail'&&state.records.some(r=>r.id===selected.recordId))await openRecord(selected.recordId,true);else renderOverview();}catch(e){notify(e.message,true);$('page-title').textContent='Unable to load workspace';}})();
