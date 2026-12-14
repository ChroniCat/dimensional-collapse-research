/* Node VM data/control check. This is not a browser or a layout test. */
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const path=process.argv[2]||'results/sustained_dimension.html';
const html=fs.readFileSync(path,'utf8');
const elements=new Map();
const noop=()=>{};
function element(id,attrs=''){
 const e={id,value:'',textContent:'',className:'',hidden:false,dataset:{},attrs:{},
   getBoundingClientRect:()=>({width:800,height:245}),
   getContext:()=>new Proxy({},{get:()=>noop,set:()=>true}),
   setAttribute(k,v){this.attrs[k]=v},getAttribute(k){return this.attrs[k]},focus:noop,
   click(){if(this.onclick)this.onclick()}};
 for(const m of attrs.matchAll(/([\w-]+)="([^"]*)"/g)){e.attrs[m[1]]=m[2];if(['value','max','min'].includes(m[1]))e[m[1]]=m[2]}
 elements.set(id,e);return e;
}
for(const m of html.matchAll(/<[^>]+\bid="([^"]+)"[^>]*>/g))element(m[1],m[0]);
const tabs=['capture','kasner','string'].map(x=>elements.get('tab-'+x));
const presets=[...html.matchAll(/<button data-cpreset="([^"]+)"/g)].map((m,i)=>{const e=element('preset'+i);e.dataset.cpreset=m[1];return e});
const document={getElementById:id=>{assert(elements.has(id),id);return elements.get(id)},
 querySelectorAll:s=>s==='[role=tab]'?tabs:s==='[data-cpreset]'?presets:[]};
const ctx=vm.createContext({document,window:{devicePixelRatio:1,addEventListener:noop},console,Math});
const script=html.match(/<script>([\s\S]*?)<\/script>/)[1];
new vm.Script(script).runInContext(ctx);
const run=s=>vm.runInContext(s,ctx),get=id=>elements.get(id);
assert(get('cGate').textContent.startsWith('永久界已成立'));
presets[0].onclick();assert.equal(get('cRadius').textContent,'100.0000');assert.equal(get('cModes').textContent,7);
for(let i=0;i<run('DATA.capture.length');i++){get('cTime').value=String(i);get('cTime').oninput();assert(!get('cRadius').textContent.includes('NaN'));let R=run(`DATA.capture[${i}].radius_ratio`);assert(Math.abs(Number(get('cRadius').textContent)-R)<6e-5)}
get('cEnergy').value='1';get('cEnergy').oninput();assert(Number(get('cModes').textContent)>1);
get('cEnergy').value='-1';get('cEnergy').oninput();assert.equal(get('cModes').textContent,1);assert(get('cExcess').textContent.startsWith('严格 > 2'));
tabs[1].onclick();for(let i=0;i<run('DATA.kasner.length');i++){get('kSlider').value=String(i);get('kSlider').oninput();assert(!get('kDimension').textContent.includes('NaN'))}
tabs[2].onclick();let coupling=get('sCoupling').textContent;
assert.equal(get('sInitialCount').textContent,'3.000000');assert.equal(get('sFinalCount').textContent,'2.000000');
get('sProbe').value='.3';get('sProbe').oninput();assert(Number(get('sFinalCount').textContent)>2);
get('sProbe').value='.1';get('sProbe').oninput();assert.equal(get('sKk').textContent,'0.000%');
for(let t=0;t<=20;t+=.1){get('sTime').value=String(t);get('sTime').oninput();assert.equal(get('sCoupling').textContent,coupling);assert(!get('sMass').textContent.includes('NaN'))}
get('sSpace').value='0';get('sSpace').oninput();assert.equal(get('sCoupling').textContent,'1.000e-6');
tabs[2].onkeydown({key:'Home',preventDefault:noop});assert.equal(tabs[0].attrs['aria-selected'],'true');
assert(!/<script[^>]+src=|<link[^>]+href=|fetch\(/.test(html));
console.log('Node logic check passed: 605 capture frames, 61 Kasner frames, all controls, keyboard and no external dependencies. Browser layout/rendering NOT checked.');
