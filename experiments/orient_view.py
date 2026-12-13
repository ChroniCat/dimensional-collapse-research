"""Standalone, data-only viewer for 13 computed final bond graphs."""
import argparse
import csv
import json
from pathlib import Path
from math import dist


def pack(folder):
    def table(name):
        with (folder/('orient_'+name+'.csv')).open(encoding='utf-8') as fh:
            return list(csv.DictReader(fh))
    points, edges, scan = map(table, ['points', 'links', 'scan'])
    def key(r):
        return int(r['size']), float(r['angle'])
    main = {key(r): r for r in scan if r['kick'] == '0' and float(r['step']) == .0005}
    out = []
    for pair in sorted({key(r) for r in points}):
        q = sorted((p for p in points if key(p) == pair), key=lambda p: int(p['node']))
        row = main[pair]
        values = []
        for i, p in enumerate(q):
            xyz = [float(p[k]) for k in 'xyz']
            coords = [round(v*10000) for v in xyz]
            if int(p['node']) != i or dist(xyz, [v/10000 for v in coords]) > 9e-5:
                raise ValueError('Position data')
            values.append(coords+[int(p['plane']), int(p['group'])])
        bonds = [[int(r['i']), int(r['j'])] for r in edges if key(r) == pair and r['live']=='1']
        if len(bonds) != int(row['bonds'])-int(row['broken']):
            raise ValueError('Link mismatch')
        out.append(dict(angle=pair[1], nodes=values, links=bonds, total=int(row['bonds']),
                        width=float(row['smallest'])))
    chart = [[a, int(r['largest']), int(r['broken'])] for (s, a), r in sorted(main.items()) if s==3]
    return dict(cases=out, chart=chart)


PAGE = """<!doctype html><html lang="zh-CN">
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>只转 0.004°，晶格会怎样断开？</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f4f6f5;color:#173545;font:15px/1.55 system-ui,"PingFang SC","Microsoft YaHei",sans-serif}main{max-width:1220px;margin:auto;padding:22px 26px}h1,h2,p{margin:0}h1{font-size:clamp(22px,2.75vw,32px);line-height:1.45}h2{font-size:17px}.tag{font-weight:600;color:#426773;font-size:12px;letter-spacing:.15em}header,nav,.row,.keys,.controls,.legend,.tools{display:flex;align-items:center;justify-content:space-between;gap:8px;flex-wrap:wrap}header{margin-bottom:16px}.desc,.keys{color:#58717b;font-size:13px}.controls,.keys,.legend,.tools{justify-content:flex-start}.legend{font-size:13px}.keys i,.legend i{width:10px;height:10px;border-radius:50%;display:inline-block}.keys span{margin-right:10px}
select,button{font:inherit;color:inherit;cursor:pointer;border:1px solid #bfd0d4;border-radius:7px;background:#fff;padding:7px 12px;white-space:nowrap;font-size:14px}button:hover{background:#eaf3f5}button:focus-visible,select:focus-visible,canvas:focus-visible{outline:3px solid #df9259;outline-offset:2px}.controls button[aria-pressed=true]{background:#10576b;border-color:#10576b;color:white}
nav{margin-bottom:12px}.paper{border-radius:13px;background:white;border:1px solid #d0dcde;overflow:hidden}.panels{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));background:#0c2230;color:#f5fafb}.panel+.panel{border-left:1px solid #385462}.panel{min-width:0}.panel .row{padding:12px 19px 0}.panel b{font-weight:500}.panel select{background:#153748;border-color:#436373;font-weight:600;padding:4px 8px;margin-left:6px}.panel option{background:#153748}.info{font-size:14px;color:#b4ced8}.info strong{color:#ffdb8d;font-size:19px}.scene{position:relative;height:clamp(244px,23vw,292px)}canvas{position:absolute;inset:0;width:100%;height:100%;touch-action:none;cursor:grab}canvas:active{cursor:grabbing}.stats{display:grid;grid-template-columns:repeat(4,1fr);padding:0 18px 15px;gap:5px}.stats small{display:block;color:#acc9d8;font-size:12px}.stats strong{font:600 20px/1.6 ui-monospace,monospace}.stats div:first-child strong{color:#ffda8a}
.tools{background:#123040;color:#d5e4ea;border-top:1px solid #345260;justify-content:space-between;padding:10px 18px}.tools button{background:#173f50;border-color:#527381;font-size:13px;padding:4px 9px}.tools button:hover{background:#265568}.hot{display:inline-block;width:22px;border-top:3px solid #ff8e66}.gone{border-top:2px dashed #ff8e66}.body{padding:16px 20px 12px}.note{font-size:15px;background:#eaf4f1;padding:11px 14px;border-radius:7px;color:#174850;margin-bottom:14px}svg{width:100%;display:block;height:118px}.foot{padding:15px 1px 0;color:#44606c;font-size:14px}.foot details{margin-top:10px}summary{cursor:pointer;color:#175768;font-weight:600}details p{margin:8px 0}a{color:#166578}button,select,.num{font-variant-numeric:tabular-nums}
@media(max-width:900px){main{padding:14px}.panel .row{padding:10px 12px 0}.stats{padding:0 10px 12px}.stats strong{font-size:17px}.tools,.body{padding:10px 12px}.legend{font-size:12px}.panel .row{gap:4px}.scene{height:215px}nav .desc{display:none}}
@media(max-width:690px){main{padding:12px 10px}header{margin-bottom:11px}.tag{font-size:11px}.desc{font-size:12px}.controls,nav{gap:6px}.controls button{font-size:12px;padding:5px 7px}.panel .row{padding:9px 7px 0;justify-content:center}.panel select{margin-left:4px;font-size:12px;padding:4px 2px}.panel b{font-size:13px}.info{font-size:13px;text-align:center;width:100%}.info strong{font-size:16px}.scene{height:clamp(118px,32vw,176px)}.stats{grid-template-columns:1fr 1fr;gap:4px 9px;padding:3px 10px 9px}.stats small{font-size:11px}.stats strong{font-size:16px}.tools button{font-size:12px;padding:4px 7px}.legend{font-size:11px;gap:5px}.body{padding:10px}.note,.foot{font-size:13px}.keys{font-size:12px}.keys span{margin-right:3px}h2{font-size:15px}svg{height:100px}}
</style>
<main>
<header><div><div class="tag">空间降维研究　/　05　·　晶格断裂</div><h1>只转 0.004°，晶格会怎样断开？</h1></div>
<p class="desc">同一自由落体轨迹　·　紧致圆半径比 0.90 → 0.05<br>比较抵达终点的独立样品　·　固有时 2.47010</p></header>
<nav><div class="controls" id="presets"><button>中心三层</button><button>外侧两层</button><button>旋转 45°</button><button>55 与 141 点</button><button>141 与 249 点</button></div><span class="desc">下拉选择 13 个实算样本</span></nav>
<section class="paper"><div class="panels">
<div class="panel"><div class="row"><label><b>A</b><select aria-label="样品 A"></select></label><div class="info"></div></div><div class="scene"><canvas tabindex="0" aria-label="样品 A 末帧，拖动或按方向键同步旋转"></canvas></div><div class="stats"></div></div>
<div class="panel"><div class="row"><label><b>B</b><select aria-label="样品 B"></select></label><div class="info"></div></div><div class="scene"><canvas tabindex="0" aria-label="样品 B 末帧，拖动或按方向键同步旋转"></canvas></div><div class="stats"></div></div>
</div>
<div class="tools"><div class="legend"><i style="background:#f4d383"></i><span id="colorKey">金色为最大块</span><span id="deltaKey"></span></div><div class="controls"><button id="rotate">斜视</button><button id="face">看分层</button><button id="compact">看厚度</button><button id="layers">按原晶面着色</button></div></div>
<div class="body"><p class="note" id="note"></p><div class="row"><h2>55 点样品的 41 个初始角度</h2><div class="keys"><i style="background:#0a7776"></i><span>最大块节点数</span><i style="background:#bd5939"></i><span>断键数</span></div></div>
<svg id="plot" aria-label="晶向与最大连通块、断键数的关系，横轴是初始角，纵轴是数量"></svg>
<p class="desc">标记线对应上方的 55 点样品。相邻点间的线仅引导读图，角度之间未插算。</p></div></section>
<div class="foot"><p>拖动任一图可同步旋转。两图同步缩放，始终共用长度比例。短标尺等于一个初始最近邻间距。转动视角不会改变晶体的初始朝向。连通块按仍能承受拉伸的键划分。</p>
<details><summary>计算方法、尺度与限制</summary>
<p>本页展示同一背景、同一材料参数下的不同初态。格距为外部 AdS 曲率半径的 10⁻⁹，晶格参数 ω = 2。方位向 Y 的初始晶面随样品一起绕紧致轴 Z 旋转。主尺度为全体节点沿最薄方向的均方根长度除以初值。颜色表示连通性或初始晶面，节点显示大小不代表实际半径。</p>
<p>使用局域线性潮汐近似。主步长上限为 0.0005，坐标显示到格距的万分之一。断键由积分器记录，未对显示坐标重新判断。0.004° 是相邻的实验取值差，不能视作临界角精度。连通不代表结构牢固。小半径区保留三个局部空间方向。</p>
<a href="https://github.com/ChroniCat/dimensional-collapse-research/blob/main/theory/M2-orientation.md">完整推导与误差检验</a>　<a href="https://github.com/ChroniCat/dimensional-collapse-research/blob/main/results/orient_scan.csv">全部 205 次计算</a></details></div>
</main>
<script>
const d=__DATA__;
const $=x=>document.getElementById(x),all=x=>[...document.querySelectorAll(x)];
const lists=all('select'),cvs=all('canvas'),buttons=all('#presets button');
const shots=d.cases,options=[[2,3],[5,6],[0,10],[0,11],[11,12]],palette=['#64a6fe','#58d1db','#ec8569','#bba4ff','#65b4a1','#ef9dba','#98ce7f','#c1cfe4','#e8ac6c','#c1c1ab'];
let az=.17,tilt=.58,byPlane=false,drag,compare=[];
const edge=e=>e[0]+'-'+e[1], mapEdges=c=>new Set(c.links.map(edge));
const {sin,cos,PI}=Math;
for(let c of shots){
 const count={};for(let p of c.nodes)count[p[4]]=(count[p[4]]||0)+1;
 c.ids=Object.keys(count).map(Number);c.max=Math.max(...Object.values(count));c.top=c.ids.find(i=>count[i]===c.max);
 c.cross=c.links.filter(([a,b])=>c.nodes[a][3]!==c.nodes[b][3]).length;
 c.extent=Math.max(...c.nodes.map(p=>Math.hypot(...p.slice(0,3))/10000))
}
for(const sel of lists){
 shots.forEach((c,i)=>sel.add(new Option(c.nodes.length+' 点 · '+c.angle.toFixed(3)+'°',i)));
 sel.onchange=refresh;
}
function choose(j){lists.forEach((s,i)=>s.selectedIndex=options[j][i]);refresh()}
buttons.forEach((b,j)=>b.onclick=()=>choose(j));
function refresh(){
 const [a,b]=lists.map(s=>shots[s.selectedIndex]);
 const preset=options.findIndex(t=>t.every((val,j)=>val===lists[j].selectedIndex));
 buttons.forEach((el,i)=>el.setAttribute('aria-pressed',String(i===preset)));
 const same=a.nodes.length===b.nodes.length;
 const diff=(x,y)=>{let other=mapEdges(y);return x.links.filter(e=>!other.has(edge(e)))};
 const onlyA=same?diff(a,b):[],onlyB=same?diff(b,a):[];
 const n=onlyA.length+onlyB.length,mark=n>0&&n<=10;
 compare=[[a,mark?onlyA:[],mark?onlyB:[]],[b,mark?onlyB:[],mark?onlyA:[]]];
 compare.forEach(([c],i)=>{
  all('.info')[i].innerHTML='<strong>'+c.ids.length+'</strong> 个连通块';
  all('.stats')[i].innerHTML=[['最大块节点',c.max],['断键 / 总键',(c.total-c.links.length)+'/'+c.total],['剩余跨面键',c.cross],['最小主尺度',c.width.toFixed(4)]].map(([k,v])=>'<div><small>'+k+'</small><strong>'+v+'</strong></div>').join('');
 });
 $('deltaKey').innerHTML=mark?'　<span class="hot"></span> 橙线为差异键　<span class="hot gone"></span> 虚线为已断':'';
 const note=['B 多保留了两条经过中心节点的键，连接了中间三个晶面。最大块由 13 点变为 37 点。','B 多保留的两条键各连接一侧的 9 个节点。虽然还有 134 条键断裂，55 个节点仍全部连通。','转过 45° 的样品保留 104 条跨面键，仍然连通。未旋转的样品恰好失去全部跨面键。','两份样品的所有跨面键都已断裂。固定格距扩大样品后，原本的五层变为九层。','249 点样品虽然断了 684 条键，仍保留 96 条跨面键，所有节点连通。'];
 $('note').textContent=note[preset]??(same?'两个样品有 '+n+' 条初始键的最终状态不同。结构由剩下的连接共同决定。':'样品保持相同格距与材料参数。节点数、球体尺寸及各壳层的相对占比一起变化。');
 draw();plot()
}
function draw(){
 if(!compare.length)return;
 const w=Math.min(...cvs.map(c=>c.clientWidth)),h=cvs[0].clientHeight;
 if(w<50||h<50)return;
 const height=Math.max(...compare.flatMap(([c])=>c.nodes.map(([x,y,z])=>Math.abs((x*cos(az)+y*sin(az))*cos(tilt)+z*sin(tilt))/10000)));
 const extent=Math.max(...compare.map(([c])=>c.extent));
 const scale=Math.min((w-25)/(2*extent),(h-28)/(2*Math.max(.69*extent,height)));
 cvs.forEach((cv,j)=>{
 const W=cv.clientWidth,H=cv.clientHeight,dpr=devicePixelRatio||1;
 cv.width=Math.round(W*dpr);cv.height=Math.round(H*dpr);
 const ctx=cv.getContext('2d');ctx.setTransform(dpr,0,0,dpr,0,0);
 function line(p,q,color,width){ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(...p.slice(0,2));ctx.lineTo(...q.slice(0,2));ctx.stroke()}
 const [c,keep,lost]=compare[j], r=Math.max(1.6,Math.min(5,scale*.112));
 function color(i){const p=c.nodes[i];return byPlane?palette[p[3]+4]:p[4]===c.top?'#f4d383':palette[c.ids.indexOf(p[4])]}
 const pos=c.nodes.map(([x,y,z])=>{const a=y*cos(az)-x*sin(az),b=x*cos(az)+y*sin(az);return [W/2+scale*a/10000,H/2-scale*(b*cos(tilt)+z*sin(tilt))/10000,b*sin(tilt)-z*cos(tilt)]});
 for(let [i,l] of c.links)line(pos[i],pos[l],color(i)===color(l)?color(i)+'99':'#bbd1d580',Math.max(.8,r*.32));
 ctx.setLineDash([3,3]);for(let [i,l] of lost)line(pos[i],pos[l],'#ff885b',Math.max(1.5,r*.6));ctx.setLineDash([]);
 for(let [i,l] of keep)line(pos[i],pos[l],'#ff885b',Math.max(2,r*.95));
 const highlighted=new Set([...keep,...lost].flat());
 pos.map((p,i)=>[p,i]).sort(([a],[b])=>b[2]-a[2]).forEach(([[x,y],i])=>{
 ctx.beginPath();ctx.arc(x,y,r,0,PI*2);ctx.fillStyle=color(i);ctx.fill();ctx.lineWidth=.7;ctx.strokeStyle='#102837';ctx.stroke();
 });
 for(const i of highlighted){const [x,y]=pos[i];ctx.beginPath();ctx.arc(x,y,r+1.5,0,2*PI);ctx.lineWidth=1.4;ctx.strokeStyle='#ff906c';ctx.stroke()}
 const k=H-10;line([12,k],[12+scale,k],'#b6d4dc',1.4);for(let x of [12,12+scale])line([x,k-3],[x,k+3],'#b6d4dc',1.4)
 })
}
function plot(){
 const svg=$('plot'),w=svg.clientWidth,h=svg.clientHeight,X=a=>32+(w-54)*a/45,Y=y=>h-22-(h-31)*y/150;
 if(w<90)return;
 let text='';
 for(let y of [0,50,100,150])text+='<path stroke="#dce5e7" d="M32 '+Y(y)+' H'+(w-22)+'"/><text x="25" y="'+(Y(y)+4)+'" text-anchor="end">'+y+'</text>';
 for(let x of [0,5,10,15,20,25,30,35,40,45])text+='<text x="'+X(x)+'" y="'+(h-4)+'" text-anchor="middle">'+x+'°</text>';
 for(const [c] of compare)if(c.nodes.length===55)text+='<path stroke="#647a8a" stroke-dasharray="3 3" d="M'+X(c.angle)+' 8V'+Y(0)+'"/>';
 for(let i of [1,2]){
 const col=i===1?'#0a7776':'#bd5939';
 text+='<polyline fill="none" stroke="'+col+'" stroke-width="1.6" points="'+d.chart.map(row=>[X(row[0]),Y(row[i])].join(',')).join(' ')+'"/>';
 for(let row of d.chart)text+='<circle fill="'+col+'" cx="'+X(row[0])+'" cy="'+Y(row[i])+'" r="2.1"><title>'+row[0]+'° · '+row[i]+'</title></circle>'
 }
 svg.innerHTML='<g fill="#536d7a" font-size="11">'+text+'</g>'
}
function view(a,b){az=a;tilt=b;draw()}
$('rotate').onclick=()=>view(.17,.58);$('face').onclick=()=>view(0,0);$('compact').onclick=()=>view(0,PI/2);
$('layers').onclick=()=>{byPlane=!byPlane;$('colorKey').textContent=byPlane?'按初始方位晶面区分':'金色为最大块';$('colorKey').previousElementSibling.style.background=byPlane?'#64a6fe':'#f4d383';$('layers').textContent=byPlane?'按连通块着色':'按原晶面着色';draw()};
for(const cv of cvs){
 cv.onpointerdown=e=>{drag=[e.clientX,e.clientY,az,tilt];cv.setPointerCapture(e.pointerId)};
 cv.onpointermove=e=>{if(drag)view(drag[2]+(e.clientX-drag[0])*.012,drag[3]+(e.clientY-drag[1])*.012)};
 cv.onlostpointercapture=()=>drag=null;
 cv.onkeydown=e=>{if(!e.key.startsWith('Arrow'))return;e.preventDefault();view(az+.1*((e.key==='ArrowRight')-(e.key==='ArrowLeft')),tilt+.1*((e.key==='ArrowUp')-(e.key==='ArrowDown')))}
}
choose(0);
new ResizeObserver(()=>{draw();plot()}).observe(cvs[0]);
</script></html>
"""


def run(folder):
    data = pack(folder)
    page = PAGE.replace('__DATA__', json.dumps(data, separators=(',', ':'), allow_nan=False))
    (folder/'orientation.html').write_text(page, encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('results'))
    run(parser.parse_args().output)
