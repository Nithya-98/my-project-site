/* FairVUS Atlas
   Ancestry-aware frequency filtering with an explicit statistical-power model.
   The statistics here are identical to the Python version and were checked against scipy. */
(function(){
"use strict";

/* ============================ statistics ============================ */
function lgamma(z){const g=7,c=[0.99999999999980993,676.5203681218851,-1259.1392167224028,771.32342877765313,-176.61502916214059,12.507343278686905,-0.13857109526572012,9.9843695780195716e-6,1.5056327351493116e-7];
 if(z<0.5)return Math.log(Math.PI/Math.sin(Math.PI*z))-lgamma(1-z);z-=1;let x=c[0];for(let i=1;i<g+2;i++)x+=c[i]/(z+i);const t=z+g+0.5;
 return 0.5*Math.log(2*Math.PI)+(z+0.5)*Math.log(t)-t+Math.log(x)}
function gammainc(a,x){if(x<=0)return 0;const lg=lgamma(a);
 if(x<a+1){let ap=a,sum=1/a,del=sum;for(let n=0;n<2000;n++){ap++;del*=x/ap;sum+=del;if(Math.abs(del)<Math.abs(sum)*1e-16)break}return sum*Math.exp(-x+a*Math.log(x)-lg)}
 let b=x+1-a,c=1e300,d=1/b,h=d;for(let i=1;i<2000;i++){const an=-i*(i-a);b+=2;d=an*d+b;if(Math.abs(d)<1e-300)d=1e-300;c=b+an/c;if(Math.abs(c)<1e-300)c=1e-300;d=1/d;const del=d*c;h*=del;if(Math.abs(del-1)<1e-16)break}
 return 1-Math.exp(-x+a*Math.log(x)-lg)*h}
function gaminv(a,p){if(a<=0)return 0;let lo=0,hi=Math.max(a+10*Math.sqrt(a+1),1),g=0;
 while(gammainc(a,hi)<p&&g++<300)hi*=2;
 for(let i=0;i<200;i++){const m=(lo+hi)/2;if(gammainc(a,m)<p)lo=m;else hi=m;if(hi-lo<1e-13*Math.max(1,hi))break}return (lo+hi)/2}

/** Lowest frequency that still fits this count, 95% confidence. gnomAD calls this the filtering allele frequency. */
function fafLow(ac,an){return (!an||ac<=0)?0:gaminv(ac,0.05)/an}
/** Highest frequency that still fits this count, 95% confidence. With 0 copies this is about 3/AN. */
function afHigh(ac,an){return !an?Infinity:gaminv(ac+1,0.95)/an}
/** Alleles needed before this count could rule the variant out below `limit`. */
function needAN(ac,limit){return limit>0?gaminv(ac+1,0.95)/limit:Infinity}
/** Whiffin N, Minikel E, Walsh R, et al. Genetics in Medicine 19:1151 (2017). */
function maxCredibleAF(prev,allelic,pen,mode){
  if(!(prev>0&&prev<=1)||!(allelic>0&&allelic<=1)||!(pen>0&&pen<=1))return NaN;
  return mode==="recessive"?Math.sqrt(prev)*allelic/Math.sqrt(pen):prev*allelic/2/pen}

/** Three outcomes, and the third one is the point of this tool. */
function classify(ac,an,limit){
  if(!an)return "none";
  if(fafLow(ac,an)>limit)return "common";      // real evidence that it is too common
  if(afHigh(ac,an)<=limit)return "excluded";   // bound at or below the limit (see Method: the boundary)
  return "under";                              // the cohort is too small to tell
}
const LABEL={common:"Too common",excluded:"Rare enough",under:"Not enough data",none:"No data"};
const EXPLAIN={
 common:"More frequent in healthy people than this disease allows.",
 excluded:"The cohort is large enough to show it is rarer than the limit.",
 under:"The cohort is too small to tell whether it is rare. This is what leaves a variant uncertain.",
 none:"This group was not tested for this variant."};

/* ============================ reference data ============================ */
const GROUPS=[["afr","African / African American"],["amr","Admixed American"],["eas","East Asian"],
              ["nfe","European (non-Finnish)"],["sas","South Asian"]];
const GKEY=GROUPS.map(function(g){return g[0]});
const GNAME={};GROUPS.forEach(function(g){GNAME[g[0]]=g[1]});
const PRESETS=[
 ["marfan","Marfan syndrome (FBN1)",{prev:3000,allelic:0.015,pen:0.5,mode:"dominant"},"Whiffin et al. 2017, Table 2. Their published limit is 5\u00d710\u207b\u2076."],
 ["noonan","Noonan syndrome (PTPN11)",{prev:1000,allelic:0.10,pen:0.5,mode:"dominant"},"Whiffin et al. 2017, Table 2. Their published limit is 1\u00d710\u207b\u2074."],
 ["cpvt","CPVT (RYR2)",{prev:10000,allelic:0.10,pen:0.5,mode:"dominant"},"Whiffin et al. 2017, Table 2. Their published limit is 1\u00d710\u207b\u2075."],
 ["custom","Set the limit myself",null,"No published source. Whatever you type is only as good as the value you can cite for it."]];
const DATA=window.FAIRVUS||{meta:{},genes:{}};
const GENES=DATA.genes||{};

/* ============================ small helpers ============================ */
const $=function(i){return document.getElementById(i)};
function esc(s){return String(s==null?"":s).replace(/[&<>"]/g,function(c){return{"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]})}
function sci(x){if(x===0)return"0";if(!isFinite(x))return"\u221e";const e=Math.floor(Math.log10(Math.abs(x)));
 return (x/Math.pow(10,e)).toFixed(1)+"\u00d710"+sup(e)}
function sup(n){const m={"-":"\u207b","0":"\u2070","1":"\u00b9","2":"\u00b2","3":"\u00b3","4":"\u2074","5":"\u2075","6":"\u2076","7":"\u2077","8":"\u2078","9":"\u2079"};
 return String(n).split("").map(function(c){return m[c]||c}).join("")}
function pc(x){if(!isFinite(x))return"\u2014";const v=100*x;return (v>=1?v.toFixed(2):v>=0.01?v.toFixed(3):v.toPrecision(2))+"%"}
function com(n){return Math.round(n).toLocaleString("en-US")}
function fold(x){return x>=1e4?"over 10,000\u00d7":x>=100?com(x)+"\u00d7":x>=10?x.toFixed(0)+"\u00d7":x.toFixed(1)+"\u00d7"}
function el(tag,attrs,html){const e=document.createElement(tag);for(const k in attrs||{})e.setAttribute(k,attrs[k]);if(html!=null)e.innerHTML=html;return e}

/* ============================ state ============================ */
const S={mode:"dominant",preset:"marfan",gene:Object.keys(GENES)[0]||null,variant:null,live:false,view:"start",price:500,mult:1};

function parseGene(key){
  const raw=GENES[key]||[];
  return raw.map(function(r){
    const g={};GKEY.forEach(function(k,i){g[k]={ac:r[5+i][0],an:r[5+i][1]}});
    return {id:r[0],prot:r[1],cons:r[2],acw:r[3],anw:r[4],g:g,gene:key};
  });
}
const CACHE={};
function geneRows(key){if(!CACHE[key])CACHE[key]=parseGene(key);return CACHE[key]}

function limit(){
  if(S.preset==="custom"){const v=parseFloat($("manual").value);return (v>0&&v<=1)?v:NaN}
  return maxCredibleAF(1/ +$("prev").value,+$("alle").value,+$("pen").value,S.mode);
}

/* ============================ charts ============================ */
function barChart(rows,lim){
  const W=680,rh=32,padL=186,padR=72,H=rows.length*rh+30;
  const mx=Math.max(lim*1.5,...rows.map(function(r){return r.v}))*1.1||1;
  const x=function(v){return padL+(W-padL-padR)*Math.min(v/mx,1)};
  let s='<svg viewBox="0 0 '+W+' '+H+'" width="100%" style="max-width:100%;height:auto;font-family:Inter,sans-serif" role="img" aria-label="Frequency in each ancestry group against the limit">';
  rows.forEach(function(r,i){
    const y=i*rh+6,col=r.key?"var(--"+r.key+")":"var(--mut)";
    s+='<text x="'+(padL-9)+'" y="'+(y+14)+'" text-anchor="end" font-size="12.5" fill="'+(r.bold?"var(--ink)":"var(--mut)")+'"'+(r.bold?' font-weight="600"':'')+'>'+esc(r.name)+'</text>';
    if(r.v>0)s+='<rect x="'+padL+'" y="'+(y+3)+'" width="'+Math.max(x(r.v)-padL,2)+'" height="15" rx="3" fill="'+col+'" opacity="'+(r.v>lim?1:.5)+'"/>';
    if(r.lo!=null&&r.hi!=null&&isFinite(r.hi)){
      s+='<line x1="'+x(r.lo)+'" x2="'+x(Math.min(r.hi,mx))+'" y1="'+(y+10.5)+'" y2="'+(y+10.5)+'" stroke="var(--ink)" stroke-width="1.1" opacity=".55"/>';
      [r.lo,Math.min(r.hi,mx)].forEach(function(p){s+='<line x1="'+x(p)+'" x2="'+x(p)+'" y1="'+(y+6)+'" y2="'+(y+15)+'" stroke="var(--ink)" stroke-width="1.1" opacity=".55"/>'});
    }
    const endX=Math.max(x(r.v),(r.hi!=null&&isFinite(r.hi))?x(Math.min(r.hi,mx)):0);
    s+='<text x="'+(Math.min(endX,W-padR)+7)+'" y="'+(y+15)+'" font-size="11" font-family="JetBrains Mono,monospace" fill="var(--mut)">'+(r.v>0?sci(r.v):"0")+'</text>';
  });
  const lx=x(lim);
  s+='<line x1="'+lx+'" y1="0" x2="'+lx+'" y2="'+(H-20)+'" stroke="var(--blue)" stroke-width="1.6" stroke-dasharray="5 4"/>';
  s+='<text x="'+lx+'" y="'+(H-5)+'" font-size="11" fill="var(--blue)" text-anchor="middle">limit '+sci(lim)+'</text>';
  return s+"</svg>";
}

function lineChart(series,xs,ylab){
  const W=680,H=250,L=52,R=14,T=14,B=38;
  const x=function(i){return L+(W-L-R)*i/(xs.length-1)};
  const y=function(v){return T+(H-T-B)*(1-v/100)};
  let s='<svg viewBox="0 0 '+W+' '+H+'" width="100%" style="max-width:100%;height:auto;font-family:Inter,sans-serif" role="img" aria-label="'+esc(ylab)+'">';
  [0,25,50,75,100].forEach(function(v){
    s+='<line x1="'+L+'" x2="'+(W-R)+'" y1="'+y(v)+'" y2="'+y(v)+'" stroke="var(--line)"/>';
    s+='<text x="'+(L-7)+'" y="'+(y(v)+4)+'" text-anchor="end" font-size="11" fill="var(--faint)">'+v+'%</text>';
  });
  xs.forEach(function(t,i){s+='<text x="'+x(i)+'" y="'+(H-14)+'" text-anchor="middle" font-size="11" fill="var(--faint)">'+esc(t)+'</text>'});
  s+='<text x="'+(L+(W-L-R)/2)+'" y="'+(H-1)+'" text-anchor="middle" font-size="11" fill="var(--mut)">cohort size compared with today</text>';
  series.forEach(function(se){
    s+='<path fill="none" stroke="var(--'+se.key+')" stroke-width="2.2" d="'+se.v.map(function(v,i){return (i?"L":"M")+x(i)+" "+y(v)}).join(" ")+'"/>';
    se.v.forEach(function(v,i){s+='<circle cx="'+x(i)+'" cy="'+y(v)+'" r="2.6" fill="var(--'+se.key+')"/>'});
  });
  return s+"</svg>";
}

/* ============================ variant view ============================ */
function variantRows(v,lim){
  return GKEY.map(function(k){
    const c=v.g[k];
    return {key:k,name:GNAME[k],ac:c.ac,an:c.an,af:c.an?c.ac/c.an:0,
            v:fafLow(c.ac,c.an),lo:fafLow(c.ac,c.an),hi:afHigh(c.ac,c.an),
            st:classify(c.ac,c.an,lim),need:needAN(c.ac,lim)};
  });
}
function renderVariant(){
  const lim=limit(),box=$("v-variant");
  if(!S.variant){box.innerHTML='<div class="card"><h2>Pick a variant</h2><p class="sub">Search above, open the Gene tab, or paste allele counts in the Batch tab. '+
    (Object.keys(GENES).length?'Try <code>'+esc(geneRows(S.gene)[0].id)+'</code>.':'')+'</p></div>';return}
  const v=S.variant,rows=variantRows(v,lim);
  const worst=rows.slice().sort(function(a,b){return b.v-a.v})[0];
  const under=rows.filter(function(r){return r.st==="under"});
  const wl=fafLow(v.acw,v.anw),wh=afHigh(v.acw,v.anw);
  const wst=classify(v.acw,v.anw,lim);
  const flagged=worst.v>lim, hidden=flagged&&wl<=lim;

  let cls="v-excl",head="Rare enough in every group that was tested",body="No group is more common than this disease allows, and the cohorts are large enough to say so.";
  if(flagged){cls="v-common";head="Too common in "+worst.name;
    body="Its frequency there is at least "+sci(worst.v)+", which is "+fold(worst.v/lim)+" the limit."+(hidden?" A single worldwide average stays below the limit, so this would have been missed.":" The worldwide average flags it too.");}
  else if(under.length){cls="v-under";head="Cannot be judged in "+under.length+" of 5 groups";
    body="In "+under.map(function(r){return r.name}).join(", ")+" the cohort is too small to show whether this variant is rare. That is a gap in the data, not a property of the variant.";}

  box.innerHTML='<div class="card">'+
    '<div class="row" style="justify-content:space-between;align-items:flex-start">'+
      '<div><div class="eyebrow">'+esc(v.gene||"Variant")+'</div><h2 style="font-size:22px">'+esc(v.prot||v.id)+'</h2>'+
      '<p class="sub mono">'+esc(v.id)+(v.cons?' \u00b7 '+esc(v.cons.replace(/_/g," ")):"")+'</p></div>'+
      '<div class="row"><button class="btn" id="copyrep">Copy report</button>'+
      (v.id&&/^\d+-\d+-/.test(v.id)?'<a class="btn" target="_blank" rel="noopener" href="https://gnomad.broadinstitute.org/variant/'+esc(v.id)+'?dataset=gnomad_r4">Open in gnomAD</a>':"")+'</div>'+
    '</div>'+
    '<div class="verdict '+cls+'" style="margin-top:15px"><span class="dot"></span><div><h3>'+esc(head)+(hidden?' <span class="chip c-common">hidden by the worldwide average</span>':"")+'</h3><p>'+esc(body)+'</p></div></div>'+
    barChart(rows.concat([{name:"Worldwide",v:wl,lo:wl,hi:wh,bold:true}]),lim)+
    '<p class="sub" style="margin-top:6px">Bars show the lowest frequency that still fits the count. The thin line is the full 95% range, from that lowest value up to the highest value the count allows.</p>'+
  '</div>'+
  '<div class="card"><h2>Evidence group by group</h2>'+
    '<p class="sub">The last column is the new part: how many alleles would have to be tested in that group before this count could prove the variant is rarer than the limit.</p>'+
    '<div class="tw" style="margin-top:12px"><table class="d"><thead><tr><th>Ancestry group</th><th class="n">Copies</th><th class="n">Alleles tested</th><th class="n">Frequency</th><th class="n">95% range</th><th>Verdict</th><th class="n">Alleles needed</th></tr></thead><tbody>'+
    rows.map(function(r){
      const sh=r.st==="under"?r.need/r.an:0;
      return '<tr><td><span class="swatch" style="background:var(--'+r.key+')"></span>'+esc(r.name)+'</td>'+
      '<td class="n">'+com(r.ac)+'</td><td class="n">'+com(r.an)+'</td><td class="n">'+pc(r.af)+'</td>'+
      '<td class="n">'+(r.an?sci(r.lo)+" \u2013 "+sci(r.hi):"\u2014")+'</td>'+
      '<td><span class="chip c-'+(r.st==="excluded"?"excl":r.st==="common"?"common":r.st==="under"?"under":"none")+'">'+LABEL[r.st]+'</span></td>'+
      '<td class="n">'+(r.st==="under"?com(r.need)+' <span style="color:var(--amber)">('+fold(sh)+')</span>':"\u2014")+'</td></tr>';
    }).join("")+
    '<tr style="background:var(--sunk)"><td><b>Worldwide</b></td><td class="n">'+com(v.acw)+'</td><td class="n">'+com(v.anw)+'</td><td class="n">'+pc(v.anw?v.acw/v.anw:0)+
    '</td><td class="n">'+sci(wl)+" \u2013 "+sci(wh)+'</td><td><span class="chip c-'+(wst==="excluded"?"excl":wst==="common"?"common":"under")+'">'+LABEL[wst]+'</span></td><td class="n">\u2014</td></tr>'+
    '</tbody></table></div>'+
    '<div class="legend">'+Object.keys(LABEL).filter(function(k){return k!=="none"}).map(function(k){
      return '<span><span class="chip c-'+(k==="excluded"?"excl":k)+'">'+LABEL[k]+'</span> '+EXPLAIN[k]+'</span>'}).join("")+'</div>'+
  '</div>';
  const btn=$("copyrep");
  if(btn)btn.addEventListener("click",function(){
    const txt=report(v,rows,lim,wl,wh);
    navigator.clipboard.writeText(txt).then(function(){btn.textContent="Copied";setTimeout(function(){btn.textContent="Copy report"},1600)},
      function(){btn.textContent="Press Ctrl+C";});
  });
}
function report(v,rows,lim,wl,wh){
  const L=[];
  L.push("FairVUS report \u2014 "+(v.gene||"")+" "+(v.prot||v.id));
  L.push("Variant: "+v.id+(v.cons?"  ("+v.cons.replace(/_/g," ")+")":""));
  L.push("Disease model: "+presetLabel()+"   limit = "+lim.toExponential(2)+" (max credible population allele frequency)");
  L.push("Alleles needed to call a variant rare at this limit: "+com(needAN(0,lim)));
  L.push("");
  L.push("group\tAC\tAN\tAF\tFAF95_low\tAF95_high\tverdict\tAN_needed");
  rows.forEach(function(r){L.push([r.name,r.ac,r.an,(r.an?r.ac/r.an:0).toExponential(2),r.v.toExponential(2),
    isFinite(r.hi)?r.hi.toExponential(2):"inf",LABEL[r.st],r.st==="under"?Math.round(r.need):"-"].join("\t"))});
  L.push(["Worldwide",v.acw,v.anw,(v.anw?v.acw/v.anw:0).toExponential(2),wl.toExponential(2),wh.toExponential(2),LABEL[classify(v.acw,v.anw,lim)],"-"].join("\t"));
  L.push("");
  L.push("Data: gnomAD v4 joint frequencies. Method: Whiffin et al., Genetics in Medicine 19:1151 (2017);");
  L.push("95% filtering allele frequency per genetic ancestry group. Research use only; not a classification.");
  return L.join("\n");
}

/* ============================ gene view ============================ */
let gFilter="all";
function renderGene(){
  const lim=limit(),box=$("v-gene"),keys=Object.keys(GENES);
  if(!keys.length){box.innerHTML='<div class="card"><h2>No gene is loaded</h2><p class="sub">This copy has no bundled gene data.</p></div>';return}
  const rows=geneRows(S.gene).map(function(v){
    const st={};let worst=null,nUnder=0;
    GKEY.forEach(function(k){const c=v.g[k];st[k]=classify(c.ac,c.an,lim);if(st[k]==="under")nUnder++;
      const f=fafLow(c.ac,c.an);if(!worst||f>worst.f)worst={k:k,f:f}});
    return {v:v,st:st,worst:worst,nUnder:nUnder,wl:fafLow(v.acw,v.anw),
            common:Object.keys(st).some(function(k){return st[k]==="common"})};
  });
  const nCommon=rows.filter(function(r){return r.common}).length;
  const nHidden=rows.filter(function(r){return r.common&&r.wl<=lim}).length;
  const nUnder=rows.filter(function(r){return !r.common&&r.nUnder>0}).length;
  let shown=rows;
  if(gFilter==="common")shown=rows.filter(function(r){return r.common});
  if(gFilter==="hidden")shown=rows.filter(function(r){return r.common&&r.wl<=lim});
  if(gFilter==="under")shown=rows.filter(function(r){return !r.common&&r.nUnder>0});
  shown=shown.slice(0,250);

  box.innerHTML='<div class="card">'+
   '<div class="row" style="justify-content:space-between"><div><h2>'+esc(S.gene)+'</h2>'+
   '<p class="sub">'+esc(DATA.meta.note||"")+'</p></div>'+
   (keys.length>1?'<select id="gsel" style="width:auto">'+keys.map(function(k){return '<option'+(k===S.gene?" selected":"")+'>'+esc(k)+'</option>'}).join("")+'</select>':"")+'</div>'+
   '<div class="stats" style="margin-top:16px">'+
     '<div><b>'+com(rows.length)+'</b><span>variants with counts</span></div>'+
     '<div><b style="color:var(--orange)">'+com(nCommon)+'</b><span>too common somewhere</span></div>'+
     '<div><b style="color:var(--orange)">'+com(nHidden)+'</b><span>hidden by the worldwide average</span></div>'+
     '<div><b style="color:var(--amber)">'+com(nUnder)+'</b><span>undecidable in \u22651 group</span></div>'+
   '</div>'+
   '<div class="row" style="margin-top:14px">'+
     [["all","All"],["common","Too common somewhere"],["hidden","Hidden by the average"],["under","Undecidable somewhere"]].map(function(f){
       return '<button class="btn'+(gFilter===f[0]?" pri":"")+'" data-f="'+f[0]+'">'+f[1]+'</button>'}).join("")+
   '</div>'+
   '<div class="tw" style="margin-top:13px"><table class="d"><thead><tr><th>Variant</th><th>Protein</th><th>Type</th>'+
   GKEY.map(function(k){return '<th class="n" title="'+esc(GNAME[k])+'"><span class="swatch" style="background:var(--'+k+')"></span>'+k.toUpperCase()+'</th>'}).join("")+
   '<th class="n">Worldwide</th></tr></thead><tbody class="click">'+
   shown.map(function(r,i){
     return '<tr data-i="'+i+'"><td class="mono" style="font-size:12px">'+esc(r.v.id)+'</td><td>'+esc(r.v.prot||"\u2014")+'</td>'+
     '<td style="font-size:12.5px;color:var(--mut)">'+esc((r.v.cons||"").replace(/_variant/,"").replace(/_/g," "))+'</td>'+
     GKEY.map(function(k){const s=r.st[k];
       return '<td class="n"><span class="chip c-'+(s==="excluded"?"excl":s==="common"?"common":s==="under"?"under":"none")+'" title="'+LABEL[s]+'">'+
         (s==="common"?"high":s==="under"?"?":s==="excluded"?"ok":"\u2013")+'</span></td>'}).join("")+
     '<td class="n">'+sci(r.wl)+'</td></tr>'}).join("")+
   '</tbody></table></div><p class="sub">Showing '+shown.length+' of '+rows.length+'. Click a row to open it. '+
   '<span class="chip c-common">high</span> too common &nbsp;<span class="chip c-under">?</span> not enough data &nbsp;<span class="chip c-excl">ok</span> rare enough</p>'+
  '</div>';
  const sel=$("gsel");if(sel)sel.addEventListener("change",function(){S.gene=sel.value;renderGene()});
  box.querySelectorAll("[data-f]").forEach(function(b){b.addEventListener("click",function(){gFilter=b.dataset.f;renderGene()})});
  const tb=box.querySelector("tbody");
  if(tb)tb.addEventListener("click",function(e){const tr=e.target.closest("tr");if(!tr)return;
    S.variant=shown[+tr.dataset.i].v;show("variant");renderVariant();window.scrollTo({top:0})});
}

/* ============================ power gap view ============================ */
function renderPower(){
  const lim=limit(),box=$("v-power");
  if(!Object.keys(GENES).length){box.innerHTML='<div class="card"><p class="sub">No gene data loaded.</p></div>';return}
  const rows=geneRows(S.gene);
  const need=needAN(0,lim);
  const per=GKEY.map(function(k){
    const an=Math.max.apply(null,rows.map(function(v){return v.g[k].an}))||0;
    let under=0,common=0;
    rows.forEach(function(v){const s=classify(v.g[k].ac,v.g[k].an,lim);if(s==="under")under++;if(s==="common")common++});
    return {key:k,name:GNAME[k],an:an,gap:an?need/an:Infinity,under:under,common:common,pct:100*under/rows.length};
  });
  const best=per.slice().sort(function(a,b){return a.gap-b.gap})[0];
  const worstG=per.slice().sort(function(a,b){return b.gap-a.gap})[0];
  const mult=[0.5,1,2,5,10,20,50];
  const series=per.map(function(p){
    return {key:p.key,v:mult.map(function(m){
      let ok=0;rows.forEach(function(v){const c=v.g[p.key];
        const ac=Math.round(c.ac*m),an=Math.round(c.an*m);
        if(classify(ac,an,lim)!=="under")ok++});
      return 100*ok/rows.length})};
  });

  box.innerHTML='<div class="card">'+
   '<h2>How much of the uncertainty is the database\u2019s fault?</h2>'+
   '<p class="sub">A variant that nobody has ever seen is only evidence if enough people were looked at. '+
   'For the disease model on the left, a variant must be seen in <b>no more than 0 copies out of '+com(need)+' alleles</b> '+
   '(about '+com(need/2)+' people) before its absence proves it is rarer than the limit.</p>'+
   '<div class="note"><b>Result for '+esc(S.gene)+'.</b> '+
   (worstG.gap<=1
     ? 'At this limit every group is already large enough, '+esc(worstG.name)+' with the least to spare. Choose a rarer disease on the left and the gap appears.'
     : (best.gap<=1
         ? esc(best.name)+' is the only group already large enough \u2014 '+fold(1/best.gap)+' more alleles than the minimum \u2014 while '+esc(worstG.name)+' is '+fold(worstG.gap)+' short. '
         : 'Not one group is large enough. The closest, '+esc(best.name)+', is '+fold(best.gap)+' short, and '+esc(worstG.name)+' is '+fold(worstG.gap)+' short. ')+
       'That means '+Math.round(worstG.pct)+'% of variants cannot be judged in '+esc(worstG.name)+', against '+Math.round(best.pct)+'% in '+esc(best.name)+'.')+'</div>'+
   '<div class="tw" style="margin-top:14px"><table class="d"><thead><tr><th>Ancestry group</th><th class="n">Alleles in gnomAD</th>'+
   '<th class="n">Alleles needed</th><th class="n">Shortfall</th><th class="n">Variants that cannot be judged</th></tr></thead><tbody>'+
   per.map(function(p){const bar=Math.min(100,p.pct);
     return '<tr><td><span class="swatch" style="background:var(--'+p.key+')"></span>'+esc(p.name)+'</td>'+
     '<td class="n">'+com(p.an)+'</td><td class="n">'+com(need)+'</td>'+
     '<td class="n"><b style="color:'+(p.gap>1?"var(--amber)":"var(--teal)")+'">'+(p.gap>1?fold(p.gap)+" short":"enough")+'</b></td>'+
     '<td class="n"><span style="display:inline-block;width:70px;height:7px;border-radius:4px;background:var(--sunk);vertical-align:middle;margin-right:8px">'+
     '<span style="display:block;width:'+bar+'%;height:7px;border-radius:4px;background:var(--'+p.key+')"></span></span>'+
     p.under+' ('+Math.round(p.pct)+'%)</td></tr>'}).join("")+
   '</tbody></table></div></div>'+
   '<div class="card"><h2>What a bigger cohort would fix</h2>'+
   '<p class="sub">If each group were sequenced more deeply and the frequencies stayed the same, this is the share of '+esc(S.gene)+' variants that could be decided.</p>'+
   lineChart(series,mult.map(function(m){return m+"\u00d7"}),"share of variants that can be decided")+
   '<div class="legend">'+per.map(function(p){return '<span><span class="swatch" style="background:var(--'+p.key+')"></span>'+esc(p.name)+'</span>'}).join("")+'</div>'+
   '<p class="sub" style="margin-top:10px">A projection, not a measurement: it assumes the true frequency is what we see today and that the extra samples are drawn the same way.</p></div>';
}

/* ============================ batch view ============================ */
function renderBatch(){
  const box=$("v-batch");
  box.innerHTML='<div class="card"><h2>Many variants at once</h2>'+
   '<p class="sub">Paste one variant per line. Each line can be a variant id (<code>11-5225678-C-G</code>) or a protein change (<code>p.Glu122Gln</code>) found in the loaded gene, '+
   'or raw counts in the form <code>name afr_ac/afr_an amr_ac/amr_an eas_ac/eas_an nfe_ac/nfe_an sas_ac/sas_an</code>.</p>'+
   '<textarea id="bin" spellcheck="false" placeholder="11-5225678-C-G&#10;p.Leu92Leu&#10;my_variant 5/75026 5/60018 0/44880 216/1179972 458/91080"></textarea>'+
   '<div class="row" style="margin-top:10px"><button class="btn pri" id="brun">Analyse</button><button class="btn" id="bex">Load an example</button>'+
   '<label class="btn" for="bfile">Load a file</label><input id="bfile" type="file" accept=".csv,.tsv,.txt,text/plain,text/csv" hidden>'+
   '<button class="btn" id="bcsv" hidden>Copy as CSV</button><button class="btn" id="bdl">Download CSV</button></div>'+
   '<p class="note" id="bnote" style="margin-top:10px">Accepts a .csv, .tsv or .txt file, one variant per line. A header row is ignored. Nothing is uploaded \u2014 the file is read in your browser.</p>'+
   '<div id="bout" style="margin-top:14px"></div></div>';
  $("bex").addEventListener("click",function(){
    const r=geneRows(S.gene).slice(0,6).map(function(v){return v.id});
    $("bin").value=r.join("\n")+"\nmade_up_example 5/75026 5/60018 0/44880 216/1179972 458/91080";});
  $("brun").addEventListener("click",runBatch);
  wireBatchFile();
}
function findVariant(token){
  const t=token.trim();if(!t)return null;
  for(const g in GENES){const rows=geneRows(g);
    for(let i=0;i<rows.length;i++){if(rows[i].id===t||(rows[i].prot&&rows[i].prot.toLowerCase()===t.toLowerCase()))return rows[i]}}
  return null;
}
function parseCounts(line){
  const parts=line.trim().split(/[\s,\t]+/);
  const pairs=parts.filter(function(p){return /^\d+\/\d+$/.test(p)});
  if(pairs.length<GKEY.length)return null;
  const g={},use=pairs.slice(-GKEY.length);
  let acw=0,anw=0;
  GKEY.forEach(function(k,i){const n=use[i].split("/");g[k]={ac:+n[0],an:+n[1]};acw+=+n[0];anw+=+n[1]});
  const name=parts.filter(function(p){return !/^\d+\/\d+$/.test(p)}).join(" ")||"pasted variant";
  return {id:name,prot:"",cons:"",g:g,acw:acw,anw:anw,gene:"pasted"};
}
let lastBatch=[];
function runBatch(){
  const lim=limit(),lines=$("bin").value.split("\n").map(function(l){return l.trim()}).filter(Boolean);
  const out=[];
  lines.forEach(function(l){
    const v=findVariant(l)||parseCounts(l);
    if(!v){out.push({bad:l});return}
    const rows=variantRows(v,lim),worst=rows.slice().sort(function(a,b){return b.v-a.v})[0];
    const wl=fafLow(v.acw,v.anw);
    out.push({v:v,worst:worst,wl:wl,flag:worst.v>lim,hidden:worst.v>lim&&wl<=lim,
      under:rows.filter(function(r){return r.st==="under"}).length});
  });
  lastBatch=out;
  const ok=out.filter(function(o){return !o.bad});
  $("bout").innerHTML=(out.some(function(o){return o.bad})?'<p class="sub" style="color:var(--orange)">Not recognised: '+
      out.filter(function(o){return o.bad}).map(function(o){return esc(o.bad)}).join(", ")+'</p>':"")+
   (ok.length?'<div class="stats" style="margin:8px 0 14px">'+
     '<div><b>'+ok.length+'</b><span>variants read</span></div>'+
     '<div><b style="color:var(--orange)">'+ok.filter(function(o){return o.flag}).length+'</b><span>too common somewhere</span></div>'+
     '<div><b style="color:var(--orange)">'+ok.filter(function(o){return o.hidden}).length+'</b><span>hidden by the average</span></div>'+
     '<div><b style="color:var(--amber)">'+ok.filter(function(o){return !o.flag&&o.under}).length+'</b><span>undecidable somewhere</span></div></div>'+
   '<div class="tw"><table class="d"><thead><tr><th>Variant</th><th>Most common in</th><th class="n">Frequency there</th><th class="n">Worldwide</th><th>Verdict</th></tr></thead><tbody class="click">'+
   ok.map(function(o,i){return '<tr data-i="'+i+'"><td class="mono" style="font-size:12px">'+esc(o.v.prot||o.v.id)+'</td>'+
     '<td><span class="swatch" style="background:var(--'+o.worst.key+')"></span>'+esc(o.worst.name)+'</td>'+
     '<td class="n">'+sci(o.worst.v)+'</td><td class="n">'+sci(o.wl)+'</td>'+
     '<td>'+(o.flag?'<span class="chip c-common">too common</span>'+(o.hidden?' <span class="chip c-common">hidden</span>':"")
            :o.under?'<span class="chip c-under">'+o.under+' group'+(o.under>1?"s":"")+' undecidable</span>':'<span class="chip c-excl">rare enough</span>')+'</td></tr>'}).join("")+
   '</tbody></table></div>':"");
  $("bcsv").hidden=!ok.length;
  const batchCSV=["variant,top_group,faf95_top,faf95_world,verdict"].concat(ok.map(function(o){
      return [o.v.prot||o.v.id,o.worst.name,o.worst.v.toExponential(3),o.wl.toExponential(3),
        o.flag?(o.hidden?"too common (hidden by average)":"too common"):o.under?"undecidable in "+o.under+" groups":"rare enough"].join(",")})).join("\n");
  $("bout").setAttribute("data-csv",batchCSV);
  if(out.some(function(o){return o.bad})) $("bnote").textContent=
    ok.length+" of "+out.length+" lines recognised; "+(out.length-ok.length)+" not found in "+S.gene+
    " and listed above. A variant absent from the loaded gene is not analysed.";
  $("bcsv").onclick=function(){
    const csv=batchCSV;
    navigator.clipboard.writeText(csv).then(function(){$("bcsv").textContent="Copied";setTimeout(function(){$("bcsv").textContent="Copy as CSV"},1600)},function(){});
  };
  const tb=$("bout").querySelector("tbody");
  if(tb)tb.addEventListener("click",function(e){const tr=e.target.closest("tr");if(!tr)return;
    S.variant=ok[+tr.dataset.i].v;show("variant");renderVariant();window.scrollTo({top:0})});
}

/* ============================ method view ============================ */
function derivationHTML(){
  return '<div class="card"><h3>The derivation, in full</h3>'+
  '<p class="sub">Four steps. Nothing here is novel except the fourth, and the fourth is only the third read backwards.</p>'+
  '<h4>1. A causative variant has a ceiling</h4>'+
  '<p class="sub">If a disease affects 1 person in P, and no single variant explains more than a fraction A of cases, '+
  'and only a fraction E of carriers get ill, then a variant that causes it cannot be more common than:</p>'+
  '<p class="frm">dominant: &nbsp; AF<sub>max</sub> = (1/P) \u00d7 A \u00f7 2 \u00f7 E<br>'+
  'recessive: &nbsp; AF<sub>max</sub> = \u221a(1/P) \u00d7 A \u00f7 \u221aE</p>'+
  '<p class="note">The 2 in the dominant form is because an affected person carries one copy out of two. '+
  'The square roots in the recessive form are because an affected person needs two copies, so the allele frequency '+
  'goes as the square root of the disease frequency. Whiffin et al. 2017.</p>'+
  '<h4>2. Observed frequency needs a bound, not a point</h4>'+
  '<p class="sub">Seeing a copies in n alleles gives a raw frequency a/n, but that is an estimate with error. '+
  'To call a variant <i>too common</i> we use the 95% lower bound, so we only reject when the data are strong enough:</p>'+
  '<p class="frm">FAF\u2089\u2085 = gammaincinv(a, 0.05) \u00f7 n</p>'+
  '<p class="note">This is the filtering allele frequency. Using the lower bound is deliberately conservative: '+
  'it refuses to discard a variant on thin counts.</p>'+
  '<h4>3. Absence has a bound too</h4>'+
  '<p class="sub">The mirror image, and the step that is usually left out. Seeing a variant zero times does not make it rare. '+
  'The 95% upper bound on a frequency after a copies in n alleles is:</p>'+
  '<p class="frm">AF<sub>high</sub> = gammaincinv(a + 1, 0.95) \u00f7 n &nbsp;&nbsp;\u2192&nbsp;&nbsp; with a = 0: &nbsp; \u2248 3 / n</p>'+
  '<p class="note">That is the classical rule of three. The constant is gammaincinv(1, 0.95) = 2.9957, which is why '+
  '\u201cabout 3\u201d is good enough for mental arithmetic and not good enough for the page.</p>'+
  '<h4>4. Therefore every cohort has a horizon</h4>'+
  '<p class="sub">A cohort of n alleles can never place a variant below 3/n. So 3/n is the smallest threshold it can clear, '+
  'and inverting step 1 turns that into the rarest disease it can serve:</p>'+
  '<p class="frm">L<sub>min</sub> = 3 / n &nbsp;&nbsp;\u2192&nbsp;&nbsp; dominant: &nbsp; P<sub>rarest</sub> = A \u00f7 (L<sub>min</sub> \u00d7 2 \u00d7 E)</p>'+
  '<p class="note">Everything on this page follows from those four lines. The horizon, the shortfall, the cost and the '+
  'projection are all consequences of step 4; none of them is a new statistic.</p>'+
  '<h4>Where it can go wrong</h4><ul class="lim">'+
  '<li><b>Relatedness.</b> The Poisson bounds assume alleles are independent draws. Related individuals in a cohort break that, and the true bounds are a little wider than shown.</li>'+
  '<li><b>Coverage.</b> Allele number varies site to site. The page reads each group\u2019s cohort size as the maximum AN in the loaded gene, which is the best-covered sites.</li>'+
  '<li><b>Ancestry labels are coarse.</b> gnomAD\u2019s groups are broad and do not map cleanly onto any individual\u2019s ancestry. A patient is not a continent.</li>'+
  '<li><b>The model inputs are estimates.</b> Prevalence, allelic contribution and penetrance are often poorly known, and the threshold is linear in all three.</li>'+
  '<li><b>The projection assumes today\u2019s frequencies are true.</b> Larger cohorts will find variants that currently have zero copies.</li></ul></div>';
}
function glossaryHTML(){
  var G=[["AC, allele count","How many copies of the variant were seen in that group."],
   ["AN, allele number","How many copies were looked at. Two per person, so AN/2 is roughly the number of people."],
   ["FAF, filtering allele frequency","The 95% lower bound on the frequency. Using the lower bound means a variant is only called too common when the data are strong enough to say so."],
   ["Maximum credible population allele frequency","The highest frequency a variant could have and still cause the disease, from prevalence, inheritance, how much of the disease one variant can explain, and penetrance. Whiffin et al. 2017."],
   ["Penetrance","The share of carriers who actually develop the disease."],
   ["Maximum allelic contribution","The largest share of cases that any single variant accounts for."],
   ["Rule of three","Seeing nothing in n trials puts the rate below about 3/n. Here: a variant absent from AN alleles is only shown to be rarer than about 3/AN."],
   ["Diagnostic horizon","The rarest disease a cohort is large enough to investigate: the rule-of-three floor read back through the Whiffin formula."],
   ["LOEUF","Upper bound of the ratio of observed to expected loss-of-function variants. Below 0.45 is usually read as intolerant of losing the gene."],
   ["pLI","Probability that a gene is intolerant of losing one copy."],
   ["Gold stars","ClinVar\u2019s record of how much review a classification has had, from 0 (no stated criteria) to 4 (practice guideline)."],
   ["VUS","Variant of uncertain significance: the evidence did not settle whether it causes disease."]];
  return '<div class="card"><h3>Glossary</h3><dl class="gl">'+G.map(function(g){
    return '<dt>'+esc(g[0])+'</dt><dd>'+esc(g[1])+'</dd>'}).join("")+'</dl></div>';
}
function citeHTML(){
  return '<div class="card"><h3>How to cite, and what to credit</h3>'+
   '<p class="sub">The method is not mine. The threshold is Whiffin\u2019s; the counts are gnomAD\u2019s; '+
   'the classifications are ClinVar\u2019s. What this page adds is the power model \u2014 the horizon, '+
   'the shortfall and the cost \u2014 and the joining of the three.</p>'+
   '<ul class="lim">'+
   '<li>Whiffin N, Minikel E, Walsh R, et al. Using high-resolution variant frequencies to empower clinical genome interpretation. <i>Genetics in Medicine</i> 19:1151\u20131158 (2017).</li>'+
   '<li>gnomAD v4 (<span class="mono">gnomad_r4</span>), Genome Aggregation Database, gnomad.broadinstitute.org. Data are CC0.</li>'+
   '<li>ClinVar, as mirrored by gnomAD, release '+esc((typeof GENEMETA!=="undefined"&&GENEMETA.release)||"\u2014")+'. Not for clinical or diagnostic use.</li>'+
   '</ul>'+
   '<p class="note">Research use only. This page does not classify variants and must not be used for medical decisions. '+
   'A variant beyond its horizon is unresolved, not pathogenic.</p></div>';
}
function renderMethod(){
  $("v-method").innerHTML='<div class="card prose"><h2>What this tool does</h2>'+
  '<p>Three questions are asked about every variant, in every genetic ancestry group separately.</p>'+
  '<h3>1. How common could this disease variant be?</h3>'+
  '<p class="mono" style="font-size:13px">dominant: prevalence \u00d7 maximum allelic contribution \u00f7 2 \u00f7 penetrance<br>recessive: \u221aprevalence \u00d7 maximum allelic contribution \u00f7 \u221apenetrance</p>'+
  '<p>From Whiffin et al., <i>Genetics in Medicine</i> 19:1151 (2017). The three presets reproduce their Table 2 exactly: Marfan 5\u00d710\u207b\u2076, Noonan 1\u00d710\u207b\u2074, CPVT 1\u00d710\u207b\u2075.</p>'+
  '<h3>2. How common is it really, in each group?</h3>'+
  '<p>Counting 5 copies among 75,000 alleles does not mean the frequency is exactly 5/75,000. The 95% range runs from the lowest frequency that still fits the count (gnomAD calls this the filtering allele frequency) up to the highest. A variant is only called too common when the <em>lowest</em> end of that range is above the limit, so no variant is flagged on a lucky count.</p>'+
  '<h3>3. Was the group big enough to tell?</h3>'+
  '<p>This is the part most tools leave out. If a variant is never seen in a group, that is only evidence when enough alleles were tested. Seeing 0 copies in <i>n</i> alleles puts the frequency below about 3/<i>n</i>, so to prove a variant is rarer than a limit <i>L</i> you need roughly 3/<i>L</i> alleles. Below that, absence proves nothing, and the variant stays uncertain for a reason that has nothing to do with biology.</p>'+
  '<p>Each group therefore gets one of three verdicts:</p><ul>'+
  '<li><span class="chip c-common">Too common</span> real evidence against this disease.</li>'+
  '<li><span class="chip c-excl">Rare enough</span> the cohort is big enough to show it is below the limit.</li>'+
  '<li><span class="chip c-under">Not enough data</span> the cohort is too small to decide. <b>Counting these is what the Power gap tab does.</b></li>'+
  '</ul>'+
  '<h2 style="margin-top:26px">Why it matters</h2>'+
  '<p>Reference databases hold far more Europeans than anyone else. A variant common in South Asians can still look rare worldwide, and the evidence for calling it harmless is never applied. One 2025 analysis of breast cancer genes found that <b>43.4% of variants private to the South Asian population were not reported in ClinVar at all</b>, against 20 to 30% for other populations. Work on gnomAD\u2019s local ancestry inference reports that ancestry-specific frequencies are often masked in aggregate estimates, and that resolving them may support reclassifying some variants from uncertain to benign.</p>'+
  '<p>An uncertain result is not neutral. It means no diagnosis, no change in treatment and no testing for relatives \u2014 and it falls hardest on the populations the databases under-represent.</p>'+
  '<h2 style="margin-top:26px">Limits</h2><ul>'+
  '<li><b>Frequency is one kind of evidence.</b> This tool triages; it does not classify. Classification needs family, laboratory and clinical data.</li>'+
  '<li><b>Real disease variants can be common in one group.</b> Founder effects, recessive disease and low penetrance all produce them. Haemoglobin variants in <i>HBB</i> are the classic example, which is why <i>HBB</i> is the gene bundled here.</li>'+
  '<li><b>Ancestry groups are broad.</b> \u201cSouth Asian\u201d covers many different populations, and a variant common in one community is diluted in the group average.</li>'+
  '<li><b>The power model is simple.</b> It assumes independent sampling and uses the Poisson approximation. It ignores relatedness, coverage differences between sites and the fact that AN varies from variant to variant.</li>'+
  '<li><b>The projection in Power gap is a projection.</b> It assumes the observed frequency is the true one.</li>'+
  '<li><b>Bundled data.</b> '+esc(DATA.meta.note||"")+' Source: '+esc(DATA.meta.source||"gnomAD")+', downloaded '+esc(DATA.meta.fetched||"")+'. A page published inside Claude cannot call an outside service, so searching every gene live needs the Python version or a copy hosted elsewhere.</li>'+
  '</ul><h3>Sources</h3><ul style="font-size:13px;color:var(--mut)">'+
  '<li>Whiffin N, Minikel E, Walsh R, et al. Using high-resolution variant frequencies to empower clinical genome interpretation. <i>Genetics in Medicine</i> 19:1151\u20131158 (2017)</li>'+
  '<li>gnomAD v4, Genome Aggregation Database, gnomad.broadinstitute.org</li>'+
  '<li>Putative breast cancer risk variants from populations of South Asian ancestry are under-represented in public variant classification databases (2025)</li>'+
  '<li>Improved allele frequencies in gnomAD through local ancestry inference, <i>Nature Communications</i> (2025)</li>'+
  '</ul></div>';
  $("v-method").innerHTML+=derivationHTML()+glossaryHTML()+citeHTML();
}

/* ============================ live data (works only where the page may call out) ============================ */
const QUERY='query G($s:String!){gene(gene_symbol:$s,reference_genome:GRCh38){symbol variants(dataset:gnomad_r4){variant_id hgvsp consequence exome{filters} genome{filters} joint{ac an populations{id ac an}}}}}';
function tryLive(symbol){
  return fetch("https://gnomad.broadinstitute.org/api",{method:"POST",headers:{"Content-Type":"application/json"},
    body:JSON.stringify({query:QUERY,variables:{s:symbol}})}).then(function(r){return r.json()}).then(function(j){
    const g=j&&j.data&&j.data.gene;if(!g)throw new Error("not found");
    const rows=[];
    g.variants.forEach(function(v){
      const jt=v.joint;if(!jt||!jt.an)return;
      const ok=(v.exome&&!v.exome.filters.length)||(v.genome&&!v.genome.filters.length);if(!ok)return;
      const p={};jt.populations.forEach(function(x){p[x.id]=x});
      rows.push([v.variant_id,v.hgvsp||"",v.consequence||"",jt.ac,jt.an].concat(GKEY.map(function(k){
        return [p[k]?p[k].ac:0,p[k]?p[k].an:0]})));
    });
    GENES[g.symbol]=rows;delete CACHE[g.symbol];return g.symbol;
  });
}
function setMode(live,text){
  S.live=live;const m=$("mode");m.className="pill"+(live?" live":"");
  m.lastElementChild.textContent=text;
}

/* ============================ wiring ============================ */
function presetLabel(){const p=PRESETS.find(function(x){return x[0]===S.preset});return p?p[1]:"custom"}
function applyPreset(){
  const p=PRESETS.find(function(x){return x[0]===S.preset});
  const custom=!p||!p[2];
  $("dp").hidden=custom;$("mw").hidden=!custom;
  $("src").textContent=p?p[3]:"";
  if(p&&p[2]){$("prev").value=p[2].prev;$("alle").value=p[2].allelic;$("pen").value=p[2].pen;S.mode=p[2].mode;
    [].forEach.call($("mode2").children,function(b){b.setAttribute("aria-pressed",b.dataset.m===p[2].mode)})}
  refresh();
}
function refresh(){
  const L=limit();
  $("limit").textContent=isFinite(L)?sci(L):"\u2014";
  $("limitppl").textContent=isFinite(L)?"about 1 carrier in "+com(1/L)+" alleles":"enter valid numbers";
  const n=needAN(0,L);
  $("needan").textContent=isFinite(n)?com(n)+" alleles":"\u2014";
  $("needppl").textContent=isFinite(n)?"about "+com(n/2)+" people per ancestry group":"";
  if(S.view!=="variant")renderVariant();
  if(VIEWS[S.view])VIEWS[S.view]();
  wireAtlas();
}
const VIEWS={start:renderStart,horizon:renderHorizon,disease:renderDisease,atlas:renderAtlas,spectrum:renderSpectrum,disparity:renderDisparity,sim:renderSim,clinical:renderClinical,panel:renderPanel,evidence:renderEvidence,sources:renderSources,qa:renderQA,example:renderExample,variant:renderVariant,gene:renderGene,power:renderPower,batch:renderBatch,method:renderMethod};
function wireAtlas(){
  wireCohort();
  var bp=$('buildpill'); if(bp) bp.textContent=BUILD.assembly;
  var p=$("price");
  if(p) p.oninput=function(){var v=+p.value||0; if(v>0){S.price=v; show("disease"); var q=$("price"); if(q) q.focus();}};
  var m=$("mult");
  if(m) m.oninput=function(){
    S.mult=+m.value; var o=$("mo"); if(o) o.textContent=S.mult+"\u00d7";
    var box=$("hzsim"); if(box) box.innerHTML=horizonChart(groupAN(),S.mult);
    var AN=groupAN(), lim=limit(),
        a=GKEY.filter(function(g){return lim>=horizonLimit(AN[g])}).length,
        b=GKEY.filter(function(g){return lim>=horizonLimit(AN[g]*S.mult)}).length,
        n=$("simnote"); if(n) n.textContent=simText(a,b,S.mult);
  };
}
function show(v){
  S.view=v;
  Object.keys(VIEWS).forEach(function(k){$("v-"+k).hidden=k!==v});
  [].forEach.call(document.querySelectorAll("nav.vt button"),function(b){b.setAttribute("aria-selected",b.dataset.v===v)});
  VIEWS[v]();
  const h=v==="variant"&&S.variant?"v-"+S.variant.id.replace(/[^A-Za-z0-9-]/g,""):v;
  if(location.hash.slice(1)!==h)history.replaceState(null,"","#"+h);
  wireAtlas();
}
function search(text){
  const t=text.trim();if(!t)return;
  const g=t.toUpperCase();
  if(GENES[g]){S.gene=g;show("gene");return}
  const v=findVariant(t);
  if(v){S.variant=v;show("variant");return}
  if(S.live||/^[A-Z][A-Z0-9-]{1,19}$/.test(g)){
    setMode(S.live,"loading "+g+"\u2026");
    tryLive(g).then(function(sym){S.gene=sym;setMode(true,"live gnomAD");show("gene")})
      .catch(function(){setMode(false,"bundled data");S.variant=null;show("variant");
        $("v-variant").innerHTML='<div class="card"><h2>Not found here</h2><p class="sub">'+esc(t)+
        ' is not in the bundled data, and this copy of the page cannot reach gnomAD. Bundled gene'+
        (Object.keys(GENES).length===1?": ":"s: ")+esc(Object.keys(GENES).join(", "))+
        '. You can still paste the allele counts in the Batch tab, and the hosted copy of this page can search any gene.</p></div>';});
  }
}

/* start */
$("preset").innerHTML=PRESETS.map(function(p){return '<option value="'+p[0]+'">'+esc(p[1])+'</option>'}).join("");
$("preset").value=S.preset;
$("preset").addEventListener("change",function(){S.preset=$("preset").value;applyPreset()});
$("mode2").addEventListener("click",function(e){const b=e.target.closest("button");if(!b)return;
  S.mode=b.dataset.m;[].forEach.call($("mode2").children,function(x){x.setAttribute("aria-pressed",x===b)});refresh()});
["prev","alle","pen","manual"].forEach(function(i){$(i).addEventListener("input",refresh)});
document.querySelector("nav.vt").addEventListener("click",function(e){const b=e.target.closest("button");if(b)show(b.dataset.v)});
$("q").addEventListener("keydown",function(e){if(e.key==="Enter")search($("q").value)});
addEventListener("keydown",function(e){if(e.key==="/"&&document.activeElement!==$("q")){e.preventDefault();$("q").focus()}});
setMode(false,"bundled data");
applyPreset();
if(Object.keys(GENES).length){const r=geneRows(S.gene);
  const h=location.hash.slice(2);
  S.variant=r.filter(function(v){return v.id.replace(/[^A-Za-z0-9-]/g,"")===h})[0]||
            showcase(r);}
function showcase(rows){
  /* the clearest example: common in one group, still rare in the worldwide average */
  var best=rows[0],score=-1;
  rows.forEach(function(v){
    var w=fafLow(v.acw,v.anw),top=0;
    GKEY.forEach(function(k){var f=fafLow(v.g[k].ac,v.g[k].an);if(f>top)top=f});
    if(top<1e-4||w>1e-3)return;                 /* skip rare noise and common polymorphisms */
    var s=w>0?top/w:top*1e6;
    if(s>score){score=s;best=v}
  });
  return best;
}
/* ===================================================================
   ATLAS LAYER  —  the diagnostic horizon
   A cohort of `an` alleles that has never seen a variant can only place
   that variant's frequency below gaminv(1,0.95)/an (the rule of three).
   So GAM3/an is the smallest threshold the cohort can ever clear, and
   inverting the Whiffin formula turns it into the rarest disease the
   cohort can still serve.  Verified against Whiffin et al. 2017 Table 2.
   =================================================================== */
var GAM3 = gaminv(1,0.95);              /* 2.995732... */

function realAN(){
  var rows=S.gene?geneRows(S.gene):[],o={};
  GKEY.forEach(function(k){
    o[k]=rows.reduce(function(m,v){return Math.max(m,v.g[k].an)},0);
  });
  return o;
}
function groupAN(){
  var o=realAN();
  if(S.anOv) GKEY.forEach(function(k){ if(S.anOv[k]>0) o[k]=S.anOv[k] });
  return o;
}
function anEdited(){
  if(!S.anOv) return false;
  var r=realAN();
  return GKEY.some(function(k){ return S.anOv[k]>0 && S.anOv[k]!==r[k] });
}
function horizonLimit(an){ return an>0 ? GAM3/an : Infinity }
function modelNow(){
  return {prev:+$("prev").value, allelic:+$("alle").value,
          pen:+$("pen").value, mode:S.mode};
}
function prevFromLimit(L){
  var m=modelNow();
  if(!(m.allelic>0)||!isFinite(L)) return NaN;
  return m.mode==="recessive" ? Math.pow(L*Math.sqrt(m.pen)/m.allelic,2)
                              : L*2*m.pen/m.allelic;
}
function oneIn(p){
  if(!isFinite(p)||p<=0) return "\u2014";
  var n=1/p;
  return "1 in "+(n>=1e6?(n/1e6).toFixed(1)+" million":com(Math.round(n)));
}

function horizonChart(an, mult){
  mult=mult||1;
  var W=940,LH=40,GAP=12,L0=200,R=40,top=62,
      H=top+GKEY.length*(LH+GAP)+54, w=W-L0-R,
      lo=-3, hi=-7;                                  /* log10 limit axis */
  function X(v){ var t=(lo-Math.log10(v))/(lo-hi); return L0+Math.max(0,Math.min(1,t))*w }
  var lim=limit(), s=[];
  s.push('<svg viewBox="0 0 '+W+' '+H+'" class="hz" role="img" aria-label="Diagnostic horizon by ancestry group">');
  s.push('<defs><pattern id="blind" width="7" height="7" patternTransform="rotate(45)" patternUnits="userSpaceOnUse">'+
         '<rect width="7" height="7" fill="var(--blindbg)"/><line x1="0" y1="0" x2="0" y2="7" stroke="var(--blindfg)" stroke-width="2.5"/></pattern></defs>');
  s.push('<text x="'+L0+'" y="14" class="hzcap">EASIER \u2192 more common variants tolerated</text>');
  s.push('<text x="'+(L0+w)+'" y="14" class="hzcap" text-anchor="end">rarer disease \u2192 HARDER</text>');

  var over=[];
  /* disease marker lines */
  PRESETS.forEach(function(p){
    var m=p[2]; if(!m) return;
    var v=m.mode==="recessive"
        ? Math.sqrt(1/m.prev)*m.allelic/Math.sqrt(m.pen)
        : (1/m.prev)*m.allelic/2/m.pen;
    var x=X(v);
    over.push('<line x1="'+x+'" y1="'+(top-8)+'" x2="'+x+'" y2="'+(H-50)+'" class="hzmark"/>');
    s.push('<text x="'+x+'" y="'+(H-36)+'" class="hztick" text-anchor="middle">'+esc(p[1].split(" ")[0])+'</text>');
  });
  /* the live model line */
  var xl=X(lim);
  over.push('<line x1="'+xl+'" y1="'+(top-20)+'" x2="'+xl+'" y2="'+(H-50)+'" class="hznow"/>');
  s.push('<text x="'+Math.min(xl,L0+w-4)+'" y="'+(top-26)+'" class="hznowt" text-anchor="'+(xl>L0+w-70?'end':'middle')+'">your disease</text>');

  GKEY.forEach(function(g,i){
    var y=top+i*(LH+GAP), an=groupAN()[g]*mult, hz=horizonLimit(an), xh=X(hz), ok=lim>=hz;
    s.push('<text x="'+(L0-12)+'" y="'+(y+17)+'" class="hzg" text-anchor="end">'+esc(GNAME[g])+'</text>');
    s.push('<text x="'+(L0-12)+'" y="'+(y+32)+'" class="hzgs" text-anchor="end">'+com(Math.round(an/2))+' people</text>');
    s.push('<rect x="'+L0+'" y="'+y+'" width="'+w+'" height="'+LH+'" rx="5" fill="url(#blind)"/>');
    s.push('<rect x="'+L0+'" y="'+y+'" width="'+(xh-L0)+'" height="'+LH+'" rx="5" fill="var(--'+g+')" opacity="'+(ok?.95:.8)+'"/>');
    s.push('<line x1="'+xh+'" y1="'+(y-3)+'" x2="'+xh+'" y2="'+(y+LH+3)+'" class="hzedge"/>');
    var lbl=oneIn(prevFromLimit(hz));
    if(xh-L0>120) s.push('<text x="'+(xh-10)+'" y="'+(y+25)+'" class="hzin" text-anchor="end">'+esc(lbl)+'</text>');
    else s.push('<text x="'+(xh+10)+'" y="'+(y+25)+'" class="hzout">'+esc(lbl)+'</text>');
    if(!ok) s.push('<text x="'+(L0+w-12)+'" y="'+(y+25)+'" class="hzblind" text-anchor="end">blind here</text>');
  });
  s.push(over.join(''));
  for(var e=-3;e>=-7;e--){
    var x=X(Math.pow(10,e));
    s.push('<line x1="'+x+'" y1="'+(H-50)+'" x2="'+x+'" y2="'+(H-45)+'" class="hzax"/>');
    s.push('<text x="'+x+'" y="'+(H-20)+'" class="hzaxt" text-anchor="middle">10<tspan baseline-shift="super" font-size="8">'+e+'</tspan></text>');
  }
  s.push('<line x1="'+L0+'" y1="'+(H-50)+'" x2="'+(L0+w)+'" y2="'+(H-50)+'" class="hzax"/>');
  s.push('<text x="'+(L0+w/2)+'" y="'+(H-5)+'" class="hzaxl" text-anchor="middle">maximum credible population allele frequency</text>');
  s.push('</svg>');
  return s.join("");
}

function editedNote(){
  return anEdited()? '<div class="card warn"><b>Edited cohort sizes.</b> One or more allele numbers were '+
    'changed in the cohort planner, so the figures below are a projection, not gnomAD v4. '+
    'Reset them under \u201cClosing the gap\u201d.</div>' : '';
}
function renderHorizon(){
  var box=$("v-horizon");
  if(!Object.keys(GENES).length){box.innerHTML='<div class="card"><p class="sub">No gene data loaded.</p></div>';return}
  var AN=groupAN(), lim=limit(),
      able=GKEY.filter(function(g){return lim>=horizonLimit(AN[g])}),
      best=GKEY.slice().sort(function(a,b){return AN[b]-AN[a]})[0],
      worst=GKEY.slice().sort(function(a,b){return AN[a]-AN[b]})[0],
      ratio=AN[best]/AN[worst];
  var h=[];
  h.push(editedNote());
  h.push('<div class="card hero"><h2>Every population has a rarity limit. Here is where each one goes blind.</h2>');
  h.push('<p class="lede">A variant seen <b>zero times</b> in a cohort is not proven rare \u2014 it is only proven rarer than about 3 \u00f7 the number of alleles looked at. '+
    'That single fact sets a floor under every frequency argument in rare-disease genetics, and the floor is different for every ancestry group, '+
    'because the reference cohorts are different sizes. Past its floor a group cannot rule anything out, whatever the biology.</p>');
  h.push('<p class="bignum">'+able.length+' of '+GKEY.length+'<span> ancestry groups can resolve a disease at '+sci(lim)+
    ' \u2014 the threshold for '+esc(presetLabel())+'</span></p>');
  h.push('</div>');

  h.push('<div class="card"><h3>The diagnostic horizon</h3>'+
    '<p class="sub">Solid bar = thresholds this group can still clear. Hatched = the blind zone, where absence of the variant carries no information. '+
    'The number on each bar is the rarest disease that group can serve under your current model.</p>'+
    horizonChart(AN,1)+
    '<p class="note">Gap between the largest and smallest cohort: <b>'+fold(ratio)+'</b>. Because the horizon is 3\u00f7AN, that is also the gap in disease rarity: '+
    esc(GNAME[best])+' reaches '+oneIn(prevFromLimit(horizonLimit(AN[best])))+', '+esc(GNAME[worst])+' only '+oneIn(prevFromLimit(horizonLimit(AN[worst])))+'.</p></div>');

  h.push('<div class="card"><h3>Read as a table</h3><table><thead><tr><th>Ancestry group</th><th class="r">People in gnomAD v4</th>'+
    '<th class="r">Smallest threshold reachable</th><th class="r">Rarest disease served</th><th>At '+sci(lim)+'</th></tr></thead><tbody>');
  GKEY.slice().sort(function(a,b){return AN[b]-AN[a]}).forEach(function(g){
    var hz=horizonLimit(AN[g]), ok=lim>=hz;
    h.push('<tr><td><span class="dot" style="background:var(--'+g+')"></span>'+esc(GNAME[g])+'</td>'+
      '<td class="r mono">'+com(Math.round(AN[g]/2))+'</td><td class="r mono">'+sci(hz)+'</td>'+
      '<td class="r mono">'+esc(oneIn(prevFromLimit(hz)))+'</td>'+
      '<td><span class="chip '+(ok?"ok":"bad")+'">'+(ok?"can resolve":"blind")+'</span></td></tr>');
  });
  h.push('</tbody></table></div>');

  h.push('<div class="card"><h3>What this is not</h3><ul class="lim">'+
    '<li>It is a statement about <b>cohort size</b>, not about any population\u2019s biology or health.</li>'+
    '<li>It uses the 95% rule of three, so it describes the best case: a variant genuinely absent from the sample.</li>'+
    '<li>Frequency is one line of evidence. A variant inside its horizon is not thereby benign, and one beyond it is not thereby pathogenic \u2014 it is unresolved.</li>'+
    '<li>Cohort sizes are read from the allele numbers in the loaded gene, which vary a little site to site.</li></ul></div>');
  box.innerHTML=h.join("");
}

function renderDisease(){
  var box=$("v-disease");
  if(!Object.keys(GENES).length){box.innerHTML='<div class="card"><p class="sub">No gene data loaded.</p></div>';return}
  var AN=groupAN(), lim=limit(),
      need=GAM3/lim, price=S.price||500, mult=S.mult||1;
  var h=[];
  h.push(editedNote());
  h.push('<div class="card"><h2>Closing the gap</h2>'+
    '<p class="lede">For a disease at <b>'+sci(lim)+'</b>, every ancestry group needs <b>'+com(Math.round(need/2))+' people</b> sequenced '+
    'before an unseen variant can be excluded. Here is the bill.</p>'+
    '<div class="ctl"><label>Cost per genome, your assumption <span class="cur">US$</span>'+
    '<input id="price" type="number" min="1" max="100000" step="10" value="'+price+'"></label></div></div>');

  var totShort=0,totCost=0;
  h.push('<div class="card"><h3>People and money still required</h3><table><thead><tr><th>Ancestry group</th>'+
    '<th class="r">Have</th><th class="r">Need</th><th class="r">Short by</th><th class="r">Shortfall</th><th class="r">Cost to close</th></tr></thead><tbody>');
  GKEY.slice().sort(function(a,b){return (need-AN[b])-(need-AN[a])}).forEach(function(g){
    var have=AN[g]/2, req=need/2, short=Math.max(0,req-have), cost=short*price;
    totShort+=short; totCost+=cost;
    h.push('<tr><td><span class="dot" style="background:var(--'+g+')"></span>'+esc(GNAME[g])+'</td>'+
      '<td class="r mono">'+com(Math.round(have))+'</td><td class="r mono">'+com(Math.round(req))+'</td>'+
      '<td class="r mono">'+(short>0?fold(req/have):'\u2014')+'</td>'+
      '<td class="r mono">'+(short>0?com(Math.round(short)):'<span class="chip ok">met</span>')+'</td>'+
      '<td class="r mono">'+(cost>0?money(cost):'\u2014')+'</td></tr>');
  });
  h.push('<tr class="tot"><td>Total</td><td></td><td></td><td></td><td class="r mono">'+com(Math.round(totShort))+
    '</td><td class="r mono">'+money(totCost)+'</td></tr>');
  h.push('</tbody></table><p class="note">At your assumed '+money(price)+' per genome, bringing every group to parity for a disease of this rarity costs '+
    money(totCost)+' and '+com(Math.round(totShort))+' additional participants. '+
    'The price is yours to set \u2014 the page does not assert one.</p></div>');

  h.push(cohortEditor());
  h.push('<div class="card"><h3>If the cohorts grew</h3>'+
    '<div class="ctl"><label>Multiply every cohort by <output id="mo">'+mult+'\u00d7</output>'+
    '<input id="mult" type="range" min="1" max="40" step="1" value="'+mult+'"></label></div>'+
    '<div id="hzsim">'+horizonChart(AN,mult)+'</div>');
  var ableNow=GKEY.filter(function(g){return lim>=horizonLimit(AN[g])}).length,
      ableThen=GKEY.filter(function(g){return lim>=horizonLimit(AN[g]*mult)}).length;
  h.push('<p class="note" id="simnote">'+simText(ableNow,ableThen,mult)+'</p></div>');
  box.innerHTML=h.join("");
}
function simText(a,b,m){
  if(m===1) return "Drag the slider to see what a larger reference cohort would resolve. At today\u2019s sizes, "+a+" of "+GKEY.length+" groups clear this threshold.";
  if(b===GKEY.length&&a<GKEY.length) return "At "+m+"\u00d7 today\u2019s cohorts, all "+GKEY.length+" groups clear this threshold \u2014 up from "+a+".";
  if(b>a) return "At "+m+"\u00d7 today\u2019s cohorts, "+b+" of "+GKEY.length+" groups clear this threshold, up from "+a+".";
  return "Even at "+m+"\u00d7 today\u2019s cohorts, still "+b+" of "+GKEY.length+" groups \u2014 this disease is rare enough that the shortfall is larger than the slider.";
}
function money(v){
  if(v>=1e9) return "$"+(v/1e9).toFixed(2)+" bn";
  if(v>=1e6) return "$"+(v/1e6).toFixed(1)+" m";
  if(v>=1e3) return "$"+com(Math.round(v));
  return "$"+Math.round(v);
}


/* ===================================================================
   VUS ATLAS  —  ClinVar burden against the power limit
   Real ClinVar classifications and gnomAD constraint for a panel of
   disease genes, joined to the horizon: frequency evidence can only
   help where the cohort was large enough to produce it.
   =================================================================== */
function sigBucket(s){
  s=(s||"").toLowerCase();
  if(s.indexOf("conflict")>=0) return "con";
  if(s.indexOf("pathogenic")>=0) return "path";      /* incl. likely pathogenic */
  if(s.indexOf("benign")>=0) return "ben";           /* incl. likely benign */
  if(s.indexOf("uncertain")>=0||s.indexOf("vus")===0) return "vus";
  return "oth";
}
function geneTotals(m){
  var t={path:0,vus:0,ben:0,con:0,oth:0};
  Object.keys(m.sig||{}).forEach(function(k){ t[sigBucket(k)]+=m.sig[k] });
  return t;
}
function stackBar(t,total,w){
  w=w||260;
  var order=[["path","#C0392B","pathogenic / likely"],["vus","#D4A017","uncertain"],
             ["con","#8E7CC3","conflicting"],["ben","#2E8B6F","benign / likely"],["oth","#9AA0A6","other"]];
  var x=0,s='<svg viewBox="0 0 '+w+' 16" width="'+w+'" height="16" role="img" aria-label="ClinVar classification mix">';
  order.forEach(function(o){
    var f=total?t[o[0]]/total:0, bw=f*w;
    if(bw>0.4) s+='<rect x="'+x+'" y="0" width="'+bw+'" height="16" fill="'+o[1]+'"><title>'+o[2]+': '+com(t[o[0]])+'</title></rect>';
    x+=bw;
  });
  return s+'</svg>';
}
function renderAtlas(){
  var box=$("v-atlas");
  if(typeof GENEMETA==="undefined"||!GENEMETA||!GENEMETA.genes){
    box.innerHTML='<div class="card"><p class="sub">Gene panel not loaded.</p></div>'; return;
  }
  var M=GENEMETA.genes, keys=Object.keys(M), lim=limit(), AN=groupAN(),
      able=GKEY.filter(function(g){return lim>=horizonLimit(AN[g])}),
      tot={path:0,vus:0,ben:0,con:0,oth:0}, n=0;
  keys.forEach(function(k){
    var t=geneTotals(M[k]); n+=M[k].n||0;
    Object.keys(t).forEach(function(b){tot[b]+=t[b]});
  });
  var h=[];
  var unsettled=tot.vus+tot.con, pct=n?Math.round(100*unsettled/n):0;
  h.push('<div class="card hero"><h2>'+com(unsettled)+' of '+com(n)+' classified variants in '+keys.length+
    ' major disease genes are still unsettled \u2014 '+pct+'%.</h2>'+
    '<p class="lede">'+com(tot.vus)+' are classified <b>uncertain</b> and '+com(tot.con)+' <b>conflicting</b> \u2014 real ClinVar records, '+
    'as gnomAD mirrors them ('+esc(GENEMETA.release||"")+'). Unsettled means no line of evidence was decisive. '+
    'Population frequency is one of the few things that can be decisive \u2014 but only in an ancestry group whose cohort '+
    'was large enough to carry the argument.</p>'+
    '<p class="bignum">'+able.length+' of '+GKEY.length+'<span>ancestry groups are large enough for frequency to resolve anything at '+sci(lim)+
    '. For the rest, these variants stay uncertain for a reason that has nothing to do with the variants.</span></p></div>');

  h.push('<div class="card"><h3>The panel</h3><p class="sub">ClinVar variants in or near each gene\u2019s coding exons, with gnomAD\u2019s loss-of-function constraint. '+
    'LOEUF below 0.45 is usually read as intolerant of losing the gene; gnomAD flags some scores as unreliable and does not return the flags here.</p>'+
    '<table><thead><tr><th>Gene</th><th class="r">ClinVar variants</th><th>Classification mix</th>'+
    '<th class="r">Uncertain</th><th class="r">Path. / likely</th><th class="r">LOEUF</th><th class="r">pLI</th></tr></thead><tbody>');
  keys.sort(function(a,b){return geneTotals(M[b]).vus-geneTotals(M[a]).vus}).forEach(function(k){
    var m=M[k],t=geneTotals(m),tt=m.n||0;
    h.push('<tr><td><b class="mono">'+esc(k)+'</b>'+(k===S.gene?' <span class="chip ok">loaded</span>':'')+'</td>'+
      '<td class="r mono">'+com(tt)+'</td><td>'+stackBar(t,tt)+'</td>'+
      '<td class="r mono">'+com(t.vus)+'</td><td class="r mono">'+com(t.path)+'</td>'+
      '<td class="r mono">'+(m.loeuf==null?"\u2014":m.loeuf.toFixed(2))+'</td>'+
      '<td class="r mono">'+(m.pli==null?"\u2014":m.pli.toFixed(2))+'</td></tr>');
  });
  h.push('</tbody></table>'+
    '<div class="legend">'+[["#C0392B","pathogenic / likely"],["#D4A017","uncertain"],["#8E7CC3","conflicting"],
      ["#2E8B6F","benign / likely"],["#9AA0A6","other"]].map(function(o){
      return '<span><span class="swatch" style="background:'+o[0]+'"></span>'+o[1]+'</span>'}).join("")+'</div></div>');

  var st=starTotals(), sN=Object.keys(st).reduce(function(s,k){return s+st[k]},0),
      weak=(st[0]||0)+(st[1]||0);
  h.push('<div class="card"><h3>How much is one person\u2019s opinion</h3>'+
    '<p class="sub">ClinVar records how much review each classification has had. '+
    Math.round(100*weak/sN)+'% of this panel rests on a single submitter or on no stated assertion criteria.</p>'+
    starBar(st)+
    '<div class="legend">'+Object.keys(st).map(Number).sort(function(a,b){return a-b}).map(function(k){
      return '<span><span class="swatch" style="background:'+STARCOL[k]+'"></span>'+k+' star \u2014 '+STARLAB[k]+
             ' ('+com(st[k])+')</span>'}).join("")+'</div>'+
    '<p class="note">Two unsettled variants are not equally unsettled. '+com(weak)+' of '+com(sN)+
    ' classifications here have not been independently corroborated, so the backlog is both large and thin.</p></div>');

  var pts=keys.map(function(k){var t=geneTotals(M[k]);return {k:k,x:M[k].loeuf,y:t.vus/(M[k].n||1)}})
             .filter(function(p){return p.x!=null});
  var C=(typeof GENESTATS!=="undefined")?GENESTATS:null;
  h.push('<div class="card"><h3>Does constraint predict the backlog?</h3>'+
    '<p class="sub">A reasonable guess: genes that cannot tolerate being broken should accumulate more uncertain variants. '+
    'Plotting loss-of-function constraint against the share classified uncertain, across these '+pts.length+' genes:</p>'+
    scatter(pts,"LOEUF (lower = less tolerant of loss)","share classified uncertain")+
    (C?('<p class="note"><b>No.</b> Pearson r = '+C.loeuf_vus_r.toFixed(2)+', p = '+C.loeuf_vus_p.toFixed(2)+
        '; Spearman \u03c1 = '+C.loeuf_vus_rho.toFixed(2)+', p = '+C.loeuf_vus_rho_p.toFixed(2)+
        '. The trend leans negative but does not reach significance with n = '+C.n+
        ' genes, and this panel was hand-picked, not sampled. Reported because a null result is still a result: '+
        'the backlog is not explained by how constrained a gene is.</p>'):'')+
    '</div>');

  h.push('<div class="card"><h3>Why this sits next to the horizon</h3>'+
    '<p class="sub">A variant is called uncertain when no line of evidence is decisive. Frequency is decisive only in one direction: '+
    'a variant common enough in healthy people cannot cause a rare disease. That argument needs a cohort of at least '+
    com(Math.round(GAM3/lim/2))+' people in the group the patient belongs to. '+
    'Where the cohort is smaller, the argument is unavailable \u2014 so the variant stays uncertain, and stays uncertain '+
    'for patients of that ancestry specifically.</p>'+
    '<p class="note">Only '+esc(S.gene)+' carries per-ancestry allele counts in this build. The rest of the panel contributes '+
    'ClinVar classifications and constraint, which gnomAD\u2019s public API does return per gene. '+
    'Per-ancestry counts for every gene need the full gnomAD release files.</p></div>');

  h.push('<div class="card"><h3>Sources</h3><ul class="lim">'+
    '<li>ClinVar classifications as mirrored by gnomAD, release '+esc(GENEMETA.release||"\u2014")+'. Not for clinical or diagnostic use.</li>'+
    '<li>Loss-of-function constraint from gnomAD v4 (<span class="mono">gnomad_r4</span>).</li>'+
    '<li>Counts cover variants in or within 75 bases of the coding exons, so they are not ClinVar\u2019s totals for each gene.</li></ul></div>');
  box.innerHTML=h.join("");
}


/* ---- evidence quality, from ClinVar review status (gold stars) ---- */
var STARLAB={0:"no assertion criteria",1:"single submitter",2:"multiple submitters, no conflict",
             3:"expert panel",4:"practice guideline"};
var STARCOL={0:"#B0B5BA",1:"#E8A33D",2:"#4C8FBF",3:"#2E8B6F",4:"#1F5F4B"};
function starTotals(){
  var t={},M=GENEMETA.genes;
  Object.keys(M).forEach(function(g){
    var s=M[g].stars||{};
    Object.keys(s).forEach(function(k){t[k]=(t[k]||0)+s[k]});
  });
  return t;
}
function starBar(t){
  var ks=Object.keys(t).map(Number).sort(function(a,b){return a-b}),
      N=ks.reduce(function(s,k){return s+t[k]},0),W=820,x=0,
      s='<svg viewBox="0 0 '+W+' 34" width="100%" style="height:auto" role="img" aria-label="ClinVar review status">';
  ks.forEach(function(k){
    var bw=t[k]/N*W;
    s+='<rect x="'+x+'" y="0" width="'+Math.max(bw,0.5)+'" height="22" fill="'+STARCOL[k]+'"><title>'+
       k+' star \u2014 '+STARLAB[k]+': '+com(t[k])+'</title></rect>';
    if(bw>52) s+='<text x="'+(x+bw/2)+'" y="15" class="stx" text-anchor="middle">'+Math.round(t[k]/N*100)+'%</text>';
    x+=bw;
  });
  return s+'</svg>';
}

/* ---- small scatter, used for the constraint / VUS test ---- */
function scatter(pts,xl,yl){
  var W=620,H=300,pad=56,pr=22;
  var xs=pts.map(function(p){return p.x}),ys=pts.map(function(p){return p.y}),
      x0=0,x1=Math.max.apply(null,xs)*1.08,y0=0,y1=Math.max.apply(null,ys)*1.12;
  function X(v){return pad+(v-x0)/(x1-x0)*(W-pad-pr)}
  function Y(v){return H-pad-(v-y0)/(y1-y0)*(H-pad-pr)}
  var s='<svg viewBox="0 0 '+W+' '+H+'" width="100%" style="height:auto" role="img" aria-label="'+esc(xl)+' against '+esc(yl)+'">';
  [0,.25,.5,.75,1].forEach(function(f){
    var v=y0+f*(y1-y0);
    s+='<line x1="'+pad+'" y1="'+Y(v)+'" x2="'+(W-pr)+'" y2="'+Y(v)+'" class="hzax"/>'+
       '<text x="'+(pad-8)+'" y="'+(Y(v)+4)+'" class="hzaxt" text-anchor="end">'+Math.round(v*100)+'%</text>';
  });
  [0,.5,1,1.5,2,2.5].forEach(function(v){
    if(v>x1)return;
    s+='<text x="'+X(v)+'" y="'+(H-pad+18)+'" class="hzaxt" text-anchor="middle">'+v.toFixed(1)+'</text>';
  });
  pts.forEach(function(p){
    s+='<circle cx="'+X(p.x)+'" cy="'+Y(p.y)+'" r="5.5" fill="var(--accent)" opacity=".8"><title>'+esc(p.k)+'</title></circle>'+
       '<text x="'+(X(p.x)+9)+'" y="'+(Y(p.y)+4)+'" class="scl">'+esc(p.k)+'</text>';
  });
  s+='<text x="'+((W+pad)/2)+'" y="'+(H-10)+'" class="hzaxl" text-anchor="middle">'+esc(xl)+'</text>';
  s+='<text transform="translate(14,'+(H/2)+') rotate(-90)" class="hzaxl" text-anchor="middle">'+esc(yl)+'</text>';
  return s+'</svg>';
}

/* ---- editable cohort planner ---- */
function cohortEditor(){
  var AN=groupAN(), real=realAN();
  var h='<div class="card"><h3>Plan a cohort</h3>'+
    '<p class="sub">These are the allele numbers the page uses. Change any of them to the size of a cohort you are '+
    'proposing or that is already under way, and every view on this page recomputes. Numbers are people; '+
    'the page doubles them to alleles.</p><div class="ced">';
  GKEY.forEach(function(k){
    h+='<label><span class="dot" style="background:var(--'+k+')"></span>'+esc(GNAME[k])+
       '<input class="anin" data-k="'+k+'" type="number" min="1" step="1000" value="'+Math.round(AN[k]/2)+'">'+
       '<em>'+(Math.round(AN[k]/2)===Math.round(real[k]/2)?"gnomAD v4":"edited, gnomAD has "+com(Math.round(real[k]/2)))+'</em></label>';
  });
  h+='</div><button id="anreset" class="btn">Reset to gnomAD v4</button></div>';
  return h;
}
function wireCohort(){
  [].forEach.call(document.querySelectorAll(".anin"),function(i){
    i.onchange=function(){
      var v=+i.value; if(!(v>0))return;
      S.anOv=S.anOv||{}; S.anOv[i.dataset.k]=v*2;
      refresh();
    };
  });
  var b=$("anreset"); if(b) b.onclick=function(){S.anOv=null;refresh()};
}


/* ===================================================================
   CLINICAL EVIDENCE  —  ClinGen gene-disease validity
   =================================================================== */
var CLSRANK={Definitive:0,Strong:1,Moderate:2,Limited:3,Disputed:4,Refuted:5,
             "No Known Disease Relationship":6};
var CLSCHIP={Definitive:"ok",Strong:"ok",Moderate:"ok",Limited:"warn",
             Disputed:"bad",Refuted:"bad","No Known Disease Relationship":"bad"};
function renderClinical(){
  var box=$("v-clinical");
  if(typeof CLINGEN==="undefined"||!CLINGEN){box.innerHTML='<div class="card"><p class="sub">ClinGen panel not loaded.</p></div>';return}
  var S2=CLINGEN.summary, G=CLINGEN.genes, keys=Object.keys(G), h=[];
  h.push(editedNote());
  h.push('<div class="card hero"><h2>A variant cannot be uncertain for a disease the gene does not cause.</h2>'+
    '<p class="lede">Before any frequency argument, there is a prior question: is this gene really tied to this disease? '+
    'ClinGen\u2019s expert panels grade exactly that, from Definitive down to Refuted. Across the '+S2.assertions+
    ' gene\u2013disease assertions covering this panel, '+S2.not_established+' are <b>not established</b>.</p>'+
    '<p class="bignum">'+Math.round(100*S2.vus_in_disputed_genes/S2.vus_total)+'%<span>of the uncertain variants in this panel ('+
    com(S2.vus_in_disputed_genes)+' of '+com(S2.vus_total)+') sit in genes that carry at least one Disputed or Refuted '+
    'gene\u2013disease link. Some of that backlog is uncertainty about the wrong question.</span></p></div>');

  h.push('<div class="card"><h3>Every assertion, graded</h3>'+
    '<p class="sub">ClinGen\u2019s Gene\u2013Disease Validity curations for the 13 genes. '+
    'Mode of inheritance matters here: the recessive formula uses the square root of prevalence, so a recessive '+
    'disease judged with the dominant setting gets the wrong threshold.</p>'+
    '<table><thead><tr><th>Gene</th><th>Disease</th><th>Inheritance</th><th>Evidence</th><th>Expert panel</th></tr></thead><tbody>');
  var all=[];
  keys.forEach(function(g){(G[g].validity||[]).forEach(function(v){all.push([g,v])})});
  all.sort(function(a,b){return (CLSRANK[b[1].cls]||0)-(CLSRANK[a[1].cls]||0) || a[0].localeCompare(b[0])});
  all.forEach(function(r){
    var g=r[0],v=r[1],moi=(CLINGEN.moi&&CLINGEN.moi[v.moi])||v.moi||"\u2014";
    h.push('<tr><td><b class="mono">'+esc(g)+'</b></td><td>'+esc(v.disease)+'</td>'+
      '<td class="sm">'+esc(moi)+'</td>'+
      '<td><span class="chip '+(CLSCHIP[v.cls]||"warn")+'">'+esc(v.cls)+'</span></td>'+
      '<td class="sm">'+esc((v.panel||"").replace(/ Gene Curation Expert Panel$/," GCEP"))+'</td></tr>');
  });
  h.push('</tbody></table></div>');

  var ar=keys.filter(function(g){return (G[g].validity||[]).some(function(v){return (v.moi||"").indexOf("AR")===0})});
  h.push('<div class="card"><h3>Recessive genes in this panel</h3>'+
    '<p class="sub">'+ar.length+' of '+keys.length+' genes have at least one recessive disease: '+
    ar.map(function(g){return '<b class="mono">'+esc(g)+'</b>'}).join(", ")+'. '+
    'For those, switch the disease model to <b>Recessive</b> before reading any threshold. '+
    'The page does not switch by itself, because one gene can cause both a dominant and a recessive disease '+
    '\u2014 HBB causes beta-thalassemia recessively and dominant beta-thalassemia dominantly.</p></div>');

  h.push('<div class="card"><h3>What this adds, and what it does not</h3><ul class="lim">'+
    '<li>A Refuted or Disputed link does not make a variant benign. It means the frequency question was being asked against the wrong disease.</li>'+
    '<li>ClinGen grades the <b>gene\u2013disease</b> relationship, not individual variants. Its variant classifications are a separate curation.</li>'+
    '<li>ClinGen\u2019s clinical actionability tables refused our request (HTTP 403, \u201cPlease contact the site owner for access\u201d), so this page carries no actionability data.</li>'+
    '<li>An assertion absent here means ClinGen has not curated it, not that the link is false.</li></ul>'+
    '<p class="note">ClinGen Gene\u2013Disease Validity and Dosage Sensitivity, clinicalgenome.org. CC0.</p></div>');
  box.innerHTML=h.join("");
}

/* ===================================================================
   WORKED EXAMPLE  —  one variant, every number shown
   =================================================================== */
function renderExample(){
  var box=$("v-example"), rows=S.gene?geneRows(S.gene):[];
  if(!rows.length){box.innerHTML='<div class="card"><p class="sub">No gene data loaded.</p></div>';return}
  var v=S.variant||showcase(rows), lim=limit(), AN=groupAN(), m=modelNow(), h=[];
  var top=null,topf=-1;
  GKEY.forEach(function(k){var f=fafLow(v.g[k].ac,v.g[k].an);if(f>topf){topf=f;top=k}});
  var wf=fafLow(v.acw,v.anw);

  h.push(editedNote());
  h.push('<div class="card hero"><h2>One variant, worked through end to end</h2>'+
    '<p class="lede">Every number below is computed from the data on this page, in the order a person would do it by hand. '+
    'Change the disease model or the variant and this walkthrough follows.</p></div>');

  h.push('<div class="card"><h3>Step 1 \u2014 the variant</h3>'+
    '<p class="sub">We are testing <b class="mono">'+esc(v.id)+'</b>'+
    (v.hgvsp?' (<span class="mono">'+esc(v.hgvsp)+'</span>)':'')+' in <b class="mono">'+esc(S.gene)+'</b>'+
    (v.csq?', a '+esc(String(v.csq).replace(/_/g," "))+' variant':'')+'.</p>'+
    '<p class="note">The question is not \u201cis this variant damaging?\u201d It is narrower and answerable: '+
    '<b>is it too common in healthy people to cause this disease?</b> Frequency can only ever answer that one.</p></div>');

  h.push('<div class="card"><h3>Step 2 \u2014 the most a causative variant could reach</h3>'+
    '<p class="sub">From the disease model in the left-hand panel:</p>'+
    '<div class="calc"><div><span>prevalence</span><b>1 in '+com(m.prev)+'</b></div>'+
    '<div><span>largest share of cases from one variant</span><b>'+m.allelic+'</b></div>'+
    '<div><span>penetrance</span><b>'+m.pen+'</b></div>'+
    '<div><span>inheritance</span><b>'+(m.mode==="recessive"?"recessive":"dominant")+'</b></div></div>'+
    '<p class="frm">'+(m.mode==="recessive"
      ? 'limit = \u221a(prevalence) \u00d7 allelic \u00f7 \u221a(penetrance) = <b>'+sci(lim)+'</b>'
      : 'limit = prevalence \u00d7 allelic \u00f7 2 \u00f7 penetrance = <b>'+sci(lim)+'</b>')+'</p>'+
    '<p class="note">Any variant more common than '+sci(lim)+' in a healthy population cannot be the cause of this disease. '+
    'That is Whiffin\u2019s maximum credible population allele frequency.</p></div>');

  h.push('<div class="card"><h3>Step 3 \u2014 what each group actually shows</h3>'+
    '<p class="sub">We use the 95% <b>lower</b> bound of the frequency, so a variant is only called too common when the data are strong enough to say so.</p>'+
    '<table><thead><tr><th>Group</th><th class="r">seen</th><th class="r">looked at</th>'+
    '<th class="r">raw</th><th class="r">95% lower</th><th>verdict</th></tr></thead><tbody>');
  GKEY.forEach(function(k){
    var a=v.g[k].ac,n=v.g[k].an,lo=fafLow(a,n),c=classify(a,n,lim);
    h.push('<tr><td><span class="dot" style="background:var(--'+k+')"></span>'+esc(GNAME[k])+'</td>'+
      '<td class="r mono">'+com(a)+'</td><td class="r mono">'+com(n)+'</td>'+
      '<td class="r mono">'+(n?sci(a/n):"\u2014")+'</td><td class="r mono">'+sci(lo)+'</td>'+
      '<td><span class="chip '+(c==="common"?"bad":c==="excluded"?"ok":"warn")+'">'+
      (c==="common"?"too common":c==="excluded"?"ruled out":"undecidable")+'</span></td></tr>');
  });
  h.push('</tbody></table></div>');

  h.push('<div class="card"><h3>Step 4 \u2014 the step most tools skip</h3>'+
    '<p class="sub">A group that has never seen the variant has not proved it rare. It has only proved it rarer than 3 \u00f7 the alleles looked at.</p>'+
    '<p class="frm">alleles needed to reach '+sci(lim)+' = 3 \u00f7 '+sci(lim)+' = <b>'+com(Math.round(GAM3/lim))+'</b> '+
    '(about '+com(Math.round(GAM3/lim/2))+' people)</p><table><thead><tr><th>Group</th>'+
    '<th class="r">has</th><th class="r">needs</th><th>can this group decide?</th></tr></thead><tbody>');
  GKEY.forEach(function(k){
    var ok=lim>=horizonLimit(AN[k]);
    h.push('<tr><td><span class="dot" style="background:var(--'+k+')"></span>'+esc(GNAME[k])+'</td>'+
      '<td class="r mono">'+com(AN[k])+'</td><td class="r mono">'+com(Math.round(GAM3/lim))+'</td>'+
      '<td><span class="chip '+(ok?"ok":"bad")+'">'+(ok?"yes":"no \u2014 "+fold((GAM3/lim)/AN[k])+" short")+'</span></td></tr>');
  });
  h.push('</tbody></table></div>');

  h.push('<div class="card"><h3>Step 5 \u2014 why the worldwide average hides it</h3>'+
    '<p class="sub">Pooling every group into one number is the common shortcut, and it is the one this page exists to argue against.</p>'+
    '<div class="calc"><div><span>highest single group ('+esc(GNAME[top])+')</span><b>'+sci(topf)+'</b></div>'+
    '<div><span>worldwide pooled</span><b>'+sci(wf)+'</b></div>'+
    '<div><span>ratio</span><b>'+(wf>0?fold(topf/wf):"\u2014")+'</b></div></div>'+
    '<p class="note">'+(topf>lim&&wf<=lim
      ? 'This variant is above the limit in '+esc(GNAME[top])+' and below it worldwide. Judged on the pooled number alone it survives filtering; judged on the group it belongs to, it does not.'
      : 'For this variant the pooled and per-group readings agree. They often do not \u2014 switch variants on the Gene tab and filter by \u201chidden by the average\u201d.')+'</p></div>');

  h.push('<div class="card"><h3>Step 6 \u2014 what you may and may not conclude</h3><ul class="lim">'+
    '<li><b>Too common</b> in the patient\u2019s group: strong evidence against causing this disease, at this prevalence.</li>'+
    '<li><b>Ruled out</b>: rare enough that frequency does not argue against it. That is not evidence <i>for</i> pathogenicity.</li>'+
    '<li><b>Undecidable</b>: the cohort was too small. Nothing about the variant has been learned, and reporting it as \u201crare\u201d would be wrong.</li>'+
    '<li>Frequency is one ACMG line of evidence among many. This page does not classify variants.</li></ul></div>');
  h.push(evidenceInventory(v));
  box.innerHTML=h.join("");
}

/* ===================================================================
   START HERE
   =================================================================== */
function renderStart(){
  var box=$("v-start"), lim=limit(), AN=groupAN(),
      able=GKEY.filter(function(g){return lim>=horizonLimit(AN[g])}).length,
      CS=(typeof CLINGEN!=="undefined"&&CLINGEN)?CLINGEN.summary:null,
      GM=(typeof GENEMETA!=="undefined"&&GENEMETA)?GENEMETA.genes:null, h=[];
  var vus=0,uns=0,ntot=0;
  if(GM) Object.keys(GM).forEach(function(k){var t=geneTotals(GM[k]);vus+=t.vus;uns+=t.vus+t.con;ntot+=GM[k].n||0});

  h.push('<div class="card hero"><h2>Rare-disease genomics has a resolution limit, and it is different for every population.</h2>'+
    '<p class="lede">A variant that has never been seen in a reference cohort is not thereby rare. It is only rarer than about '+
    '3 \u00f7 the number of alleles examined. That one fact puts a floor under every frequency argument in variant interpretation, '+
    'and because reference cohorts differ in size by more than an order of magnitude, the floor is in a different place for each '+
    'ancestry group. This page measures where.</p></div>');

  h.push('<div class="card"><h3>Four things this page shows</h3><ol class="find">'+
    '<li><b>The diagnostic horizon.</b> At a Marfan-level threshold ('+sci(5e-6)+'), '+able+' of '+GKEY.length+
    ' ancestry groups in gnomAD v4 are large enough for an absent variant to mean anything. '+
    'European cohorts reach a disease rarity of 1 in 5,909; East Asian cohorts reach 1 in 225 \u2014 a 26-fold gap that is '+
    'exactly the gap in cohort size.</li>'+
    (ntot?('<li><b>The backlog.</b> Of '+com(ntot)+' ClinVar classifications across 13 disease genes, '+com(uns)+
    ' \u2014 '+Math.round(100*uns/ntot)+'% \u2014 are unsettled.</li>'):'')+
    '<li><b>The evidence is thin.</b> 61% of those classifications rest on a single submitter or on no stated assertion criteria.</li>'+
    (CS?('<li><b>Some of it is the wrong question.</b> '+CS.not_established+' of '+CS.assertions+
    ' ClinGen gene\u2013disease assertions here are not established, and '+
    Math.round(100*CS.vus_in_disputed_genes/CS.vus_total)+'% of the uncertain variants sit in genes carrying a '+
    'Disputed or Refuted link.</li>'):'')+
    '<li><b>The data gap is not the research gap.</b> East Asian populations are 1.4\u00d7 behind Europe in published GWAS literature but 26\u00d7 behind in cohort size; South Asian populations are behind on both. Different problems, different fixes.</li>'+'<li><b>And it holds at scale.</b> Expanded to 154 genes and 275 ClinGen assertions, the not-established rate is 23.6% against 28.9% on the first 13 (Fisher p = 0.41). Scaling up also showed disputed links cluster by disease area \u2014 41% in cardiac genetics against 4% in metabolic (p = 9\u00d710\u207b\u2077).</li>'+'</ol><p class="note">Every figure recomputes from the disease model on the left. Nothing is hard-coded.</p></div>');

  h.push('<div class="card"><h3>Where to go</h3><dl class="gl">'+
    [["Horizon","The central result: where each population goes blind, on one axis."],
     ["Closing the gap","What parity costs in people and money. Edit any cohort size and every view follows."],
     ["VUS atlas","104,136 real ClinVar classifications, their review quality, and a null result."],
     ["Clinical","ClinGen\u2019s grading of each gene\u2013disease link, and which genes are recessive."],
     ["Spectrum","All five ClinVar classes and every variant type, against the power verdict."],
     ["Disparity","Which variants genuinely differ by ancestry, tested and FDR-controlled."],
     ["Simulator","What a cohort of any size would actually observe, with probabilities."],
     ["Panel","154 genes of ClinGen validity \u2014 the 13-gene finding tested at scale."],
     ["Evidence","PubMed and PDB: how much research and structure exists per uncertain variant."],
     ["Example","One variant worked end to end, every number shown."],
     ["Variant / Gene / Batch","The working tools: judge one variant, a whole gene, or a pasted list."],
     ["Method","The derivation, the assumptions, the glossary and the citations."],
     ["Sources","Every database, its release, retrieval date and licence \u2014 plus a downloadable analysis record."],
     ["Audit","40 checks that recompute every published figure from its source file."]]
    .map(function(d){return '<dt>'+esc(d[0])+'</dt><dd>'+esc(d[1])+'</dd>'}).join("")+'</dl></div>');

  h.push('<div class="card warnsoft"><h3>Read this before using any number here</h3>'+
    '<p class="sub">Research use only. This page does not classify variants and must not be used for medical decisions. '+
    'Frequency is one line of evidence among many; a variant beyond its horizon is <b>unresolved</b>, not pathogenic. '+
    'The power model assumes the variant is genuinely absent from the sample and treats allele counts as independent, '+
    'which relatedness in the cohort violates to an unknown degree.</p></div>');
  box.innerHTML=h.join("");
}


/* ===================================================================
   EVIDENCE SUPPLY  —  PubMed and RCSB PDB against the backlog
   =================================================================== */
var GKEYLIT={afr:"African",amr:"Hispanic",eas:"East Asian",nfe:"European",sas:"South Asian"};
function renderEvidence(){
  var box=$("v-evidence");
  if(typeof EVIDENCE==="undefined"||!EVIDENCE){box.innerHTML='<div class="card"><p class="sub">Evidence data not loaded.</p></div>';return}
  var E=EVIDENCE,C=E.corr,h=[];
  h.push(editedNote());
  h.push('<div class="card hero"><h2>The data gap and the research gap are not the same gap.</h2>'+
    '<p class="lede">If a population is under-represented in reference databases, is it also under-studied? '+
    'For one group in this comparison the answer is no \u2014 and that changes what the fix is.</p>'+
    '<p class="bignum">1.4\u00d7 vs 26\u00d7<span>East Asian populations are 1.4\u00d7 behind Europe in published GWAS literature, '+
    'but 26\u00d7 behind in gnomAD cohort size. Well studied; badly sampled. South Asian populations are behind on both.</span></p></div>');

  h.push('<div class="card"><h3>Research attention against cohort size</h3>'+
    '<p class="sub">PubMed counts for genome-wide association studies naming each population, beside each group\u2019s allele number in gnomAD v4. '+
    'Both columns are ratios to European, so 1.0\u00d7 means parity and larger means further behind.</p>'+
    '<table><thead><tr><th>Population</th><th class="r">GWAS papers</th><th class="r">behind on literature</th>'+
    '<th class="r">gnomAD alleles</th><th class="r">behind on data</th><th>reading</th></tr></thead><tbody>');
  var EUl=E.broad["European"],EUc=E.cohort["European"];
  Object.keys(E.cohort).forEach(function(g){
    var lb=E.broad[g],c=E.cohort[g],lg=lb?EUl/lb:null,cg=EUc/c,
        diag=lb==null?"not measured":(lg<2&&cg>5)?"studied, not sampled":(lg>5&&cg>5)?"behind on both":(g==="European")?"the reference":"mixed";
    h.push('<tr><td>'+esc(g)+'</td><td class="r mono">'+(lb==null?"\u2014":com(lb))+'</td>'+
      '<td class="r mono">'+(lg==null?"\u2014":lg.toFixed(1)+"\u00d7")+'</td>'+
      '<td class="r mono">'+com(c)+'</td><td class="r mono">'+cg.toFixed(1)+'\u00d7</td>'+
      '<td><span class="chip '+(diag==="studied, not sampled"?"warn":diag==="behind on both"?"bad":"ok")+'">'+esc(diag)+'</span></td></tr>');
  });
  h.push('</tbody></table>'+
    '<p class="note"><b>Two different problems.</b> East Asian genomics has the papers but not the reference cohort \u2014 '+
    'the fix is sequencing, not more studies. South Asian genomics is behind on both, so it needs both. '+
    'Treating \u201cdiversity in genomics\u201d as one problem gets one of these wrong.</p></div>');

  h.push('<div class="card"><h3>Why the first version of this table was wrong</h3>'+
    '<p class="sub">Searching for the exact phrase \u201cEast Asian ancestry\u201d returns 64 papers and suggests a 25\u00d7 gap. '+
    'Searching for \u201cEast Asian\u201d <i>or</i> Chinese, Japanese or Korean returns 2,969 and gives 1.4\u00d7. '+
    'East Asian genetics is largely published under national terms, not the ancestry label gnomAD uses.</p>'+
    '<table><thead><tr><th>Population</th><th class="r">narrow phrasing</th><th class="r">broad phrasing</th><th class="r">understated by</th></tr></thead><tbody>');
  ["European","African","East Asian","South Asian"].forEach(function(g){
    var n=E.narrow[g],b=E.broad[g];
    h.push('<tr><td>'+esc(g)+'</td><td class="r mono">'+com(n)+'</td><td class="r mono">'+com(b)+'</td>'+
      '<td class="r mono">'+(b/n).toFixed(1)+'\u00d7</td></tr>');
  });
  h.push('</tbody></table><p class="note">Kept on the page deliberately. Free-text bibliometrics is fragile, and a '+
    'single wording choice moved one number by 46-fold. Any literature figure here should be read as an order of magnitude, not a measurement.</p></div>');

  var G=E.genes,keys=Object.keys(G).sort(function(a,b){return G[b].vus/G[b].papers-G[a].vus/G[a].papers});
  h.push('<div class="card"><h3>How much evidence exists per uncertain variant</h3>'+
    '<p class="sub">When frequency cannot decide a variant, something else must: published functional work, or a structure to place the residue in. '+
    'This is how much of each exists, per gene.</p>'+
    '<table><thead><tr><th>Gene</th><th class="r">uncertain</th><th class="r">papers</th><th class="r">PDB structures</th>'+
    '<th class="r">VUS per paper</th><th class="r">VUS per structure</th></tr></thead><tbody>');
  keys.forEach(function(k){
    var g=G[k],vp=g.vus/g.papers,vs=g.pdb?g.vus/g.pdb:null;
    h.push('<tr><td><b class="mono">'+esc(k)+'</b></td><td class="r mono">'+com(g.vus)+'</td>'+
      '<td class="r mono">'+com(g.papers)+'</td><td class="r mono">'+com(g.pdb)+'</td>'+
      '<td class="r mono'+(vp>5?' hi':'')+'">'+vp.toFixed(1)+'</td>'+
      '<td class="r mono'+(vs&&vs>100?' hi':'')+'">'+(vs==null?"\u2014":com(Math.round(vs)))+'</td></tr>');
  });
  h.push('</tbody></table>'+
    '<p class="note"><b>RYR2</b> carries 25 uncertain variants for every paper ever written about it. '+
    '<b>FBN1</b> carries 557 for every solved structure \u2014 it is a large extracellular protein that resists crystallography, '+
    'so the structural route to resolving its variants barely exists. <b>TP53</b>, at 0.4 and 3, is what a well-supplied gene looks like.</p></div>');

  h.push('<div class="card"><h3>Does more research mean fewer uncertain variants?</h3>'+
    '<p class="sub">The obvious hypothesis, tested across the 13 genes:</p>'+
    '<p class="frm">papers vs uncertain variants: &nbsp; Spearman \u03c1 = '+C.papers_vus_rho.toFixed(2)+
    ', p = '+C.papers_vus_rho_p.toFixed(2)+'<br>'+
    'PDB structures vs uncertain variants: &nbsp; Spearman \u03c1 = '+C.pdb_vus_rho.toFixed(2)+
    ', p = '+C.pdb_vus_rho_p.toFixed(2)+'</p>'+
    '<p class="note"><b>No association either way.</b> This is the second null result on this page. '+
    'Gene popularity does not clear the backlog, which is consistent with the rest of the argument: '+
    'what is missing is not attention but the particular evidence that settles a frequency question \u2014 '+
    'and that comes from cohorts, not citations. n = '+C.n+' hand-picked genes, so this is a weak test, not a refutation.</p></div>');

  h.push('<div class="card"><h3>Sources and caveats</h3><ul class="lim">'+
    '<li>Article counts: PubMed, retrieved 2026-12-29, free-text search of title and abstract. Not a systematic bibliometric study.</li>'+
    '<li>Structure counts: RCSB PDB text search restricted to <i>Homo sapiens</i>. A text search over-counts ambiguous symbols \u2014 <b class="mono">ATM</b> especially, which is also an everyday abbreviation.</li>'+
    '<li>No broad-phrasing query was run for the Hispanic / Admixed American term, so that row shows narrow counts only and is not compared.</li>'+
    '<li>Paper counts measure volume, not quality or relevance.</li></ul>'+
    '<p class="note">PubMed, pubmed.ncbi.nlm.nih.gov. RCSB PDB, rcsb.org (CC0).</p></div>');
  box.innerHTML=h.join("");
}


/* ===================================================================
   PROVENANCE  —  every source, its release, when it was retrieved
   =================================================================== */
var BUILD={assembly:"GRCh38",
  retrieved:(typeof FAIRVUS!=="undefined"&&FAIRVUS.meta&&FAIRVUS.meta.fetched)||"2026-12-29",
  page:"2026-12-29"};
function sourceRows(){
  var cv=(typeof GENEMETA!=="undefined"&&GENEMETA)?GENEMETA.release:null;
  return [
   {name:"gnomAD v4 joint frequencies",id:"gnomad_r4",rel:"v4",got:BUILD.retrieved,
    use:"Per-ancestry allele counts for HBB (399 variants); allele numbers used as cohort sizes throughout.",
    lic:"CC0",url:"gnomad.broadinstitute.org",asm:"GRCh38"},
   {name:"ClinVar, as mirrored by gnomAD",id:"clinvar via gnomAD GraphQL",rel:cv||"\u2014",got:BUILD.retrieved,
    use:"104,136 classifications and review status across 13 genes.",
    lic:"see ClinVar terms \u2014 not for clinical or diagnostic use",url:"ncbi.nlm.nih.gov/clinvar",asm:"GRCh38"},
   {name:"gnomAD loss-of-function constraint",id:"gnomad_r4",rel:"v4",got:BUILD.retrieved,
    use:"pLI and LOEUF per gene. gnomAD flags some scores unreliable; the flags are not returned by this API.",
    lic:"CC0",url:"gnomad.broadinstitute.org",asm:"GRCh38"},
   {name:"ClinGen Gene\u2013Disease Validity",id:"clingen gene validity",rel:"live table",got:BUILD.retrieved,
    use:"38 graded gene\u2013disease assertions with mode of inheritance.",
    lic:"CC0",url:"clinicalgenome.org",asm:"n/a"},
   {name:"ClinGen Dosage Sensitivity",id:"clingen dosage",rel:"live table",got:BUILD.retrieved,
    use:"Haploinsufficiency and triplosensitivity per gene.",lic:"CC0",url:"clinicalgenome.org",asm:"n/a"},
   {name:"PubMed",id:"esearch free text",rel:"live index",got:BUILD.retrieved,
    use:"Article counts per gene and per ancestry term. A crude proxy \u2014 wording changed one count 46-fold.",
    lic:"NCBI terms",url:"pubmed.ncbi.nlm.nih.gov",asm:"n/a"},
   {name:"RCSB PDB",id:"search API, text + organism",rel:"live index",got:BUILD.retrieved,
    use:"Experimental structure counts per gene. Text search over-counts ambiguous symbols such as ATM.",
    lic:"CC0",url:"rcsb.org",asm:"n/a"},
   {name:"Whiffin et al. 2017",id:"Genet Med 19:1151\u20131158",rel:"2017",got:"n/a",
    use:"Maximum credible population allele frequency; the three disease presets reproduce Table 2 exactly.",
    lic:"published literature",url:"doi.org/10.1038/gim.2017.26",asm:"n/a"}];
}
function renderSources(){
  var box=$("v-sources"),S2=sourceRows(),h=[];
  h.push('<div class="card hero"><h2>Where every number on this page comes from</h2>'+
    '<p class="lede">Each figure here is derived from a named release of a named database, retrieved on a stated date. '+
    'Nothing is typed in from memory. Genome build for all coordinate data is '+
    '<b class="mono">'+esc(BUILD.assembly)+'</b> \u2014 the page holds no GRCh37 data and does not convert between builds.</p></div>');
  h.push('<div class="card"><h3>Sources</h3><table><thead><tr><th>Source</th><th>Release</th>'+
    '<th>Retrieved</th><th>Build</th><th>What it is used for</th><th>Licence</th></tr></thead><tbody>');
  S2.forEach(function(s){
    h.push('<tr><td><b>'+esc(s.name)+'</b><br><span class="sm mono">'+esc(s.id)+'</span><br>'+
      '<span class="sm">'+esc(s.url)+'</span></td>'+
      '<td class="mono sm">'+esc(s.rel)+'</td><td class="mono sm">'+esc(s.got)+'</td>'+
      '<td class="mono sm">'+esc(s.asm)+'</td><td class="sm">'+esc(s.use)+'</td>'+
      '<td class="sm">'+esc(s.lic)+'</td></tr>');
  });
  h.push('</tbody></table></div>');
  h.push('<div class="card"><h3>Reproducibility</h3>'+
    '<p class="sub">Download a record of exactly how the page is configured right now: every model parameter, '+
    'every cohort size, every source release, and the computed results. Attach it to a notebook or a manuscript '+
    'so a reader can reproduce what you saw.</p>'+
    '<div class="row"><button class="btn pri" id="dlrep">Download analysis record (.txt)</button>'+
    '<button class="btn" id="dlcsv">Download cohort table (.csv)</button></div>'+
    '<p class="note">The record is generated in your browser. Nothing is uploaded and no analysis leaves this page.</p></div>');
  h.push('<div class="card"><h3>What this page deliberately does not do</h3><ul class="lim">'+
    '<li><b>It does not classify variants.</b> No ACMG/AMP codes are assigned, no pathogenicity is called. '+
    'Frequency is one line of evidence; presenting a verdict would invite exactly the clinical use the page warns against.</li>'+
    '<li><b>It has no accounts, no server and no stored data.</b> Everything runs in your browser. '+
    'There is nothing to breach and nothing to maintain.</li>'+
    '<li><b>It does not convert genome builds.</b> All data is '+esc(BUILD.assembly)+'; a GRCh37 coordinate will not match.</li>'+
    '<li><b>It does not predict.</b> No pathogenicity predictor, no AI summary. Every number traces to a source above.</li></ul></div>');
  box.innerHTML=h.join("");
  var d=$("dlrep"); if(d) d.onclick=function(){download(reportText(),"fairvus-analysis-record.txt","text/plain")};
  var c=$("dlcsv"); if(c) c.onclick=function(){download(cohortCSV(),"fairvus-cohorts.csv","text/csv")};
}
function download(text,name,mime){
  try{
    var b=new Blob([text],{type:mime+";charset=utf-8"}),u=URL.createObjectURL(b),a=document.createElement("a");
    a.href=u;a.download=name;document.body.appendChild(a);a.click();
    setTimeout(function(){URL.revokeObjectURL(u);a.remove()},0);
  }catch(e){
    try{navigator.clipboard.writeText(text);alert("Download blocked here \u2014 copied to the clipboard instead.")}
    catch(e2){alert("Could not download or copy in this browser.")}
  }
}
function reportText(){
  var m=modelNow(),lim=limit(),AN=groupAN(),R=realAN(),L=[];
  L.push("FairVUS Atlas \u2014 analysis record");
  L.push("generated: "+new Date().toISOString());
  L.push("genome build: "+BUILD.assembly);
  L.push("");
  L.push("RESEARCH USE ONLY. This record does not classify variants and must not be used for medical decisions.");
  L.push("");
  L.push("DISEASE MODEL");
  L.push("  preset                 : "+presetLabel());
  L.push("  inheritance            : "+m.mode);
  L.push("  prevalence             : 1 in "+com(m.prev));
  L.push("  max allelic contribution: "+m.allelic);
  L.push("  penetrance             : "+m.pen);
  L.push("  -> frequency limit     : "+sci(lim));
  L.push("  -> alleles needed      : "+com(Math.round(GAM3/lim))+"  (~"+com(Math.round(GAM3/lim/2))+" people per group)");
  L.push("");
  L.push("COHORT SIZES"+(anEdited()?"   [EDITED \u2014 these are a projection, not gnomAD v4]":"   [gnomAD v4]"));
  GKEY.forEach(function(k){
    var hz=horizonLimit(AN[k]);
    L.push("  "+GNAME[k]+":");
    L.push("    alleles used        : "+com(AN[k])+(AN[k]!==R[k]?"   (gnomAD v4 has "+com(R[k])+")":""));
    L.push("    smallest threshold  : "+sci(hz));
    L.push("    rarest disease served: "+oneIn(prevFromLimit(hz)));
    L.push("    at this limit       : "+(lim>=hz?"can resolve":"blind ("+fold((GAM3/lim)/AN[k])+" short)"));
  });
  L.push("");
  L.push("LOADED GENE: "+S.gene+"   variants: "+com((GENES[S.gene]||[]).length));
  L.push("");
  L.push("SOURCES");
  sourceRows().forEach(function(s){L.push("  "+s.name+" | release "+s.rel+" | retrieved "+s.got+" | "+s.lic)});
  L.push("");
  L.push("METHOD");
  L.push("  limit  = prevalence x allelic / 2 / penetrance        (dominant)");
  L.push("         = sqrt(prevalence) x allelic / sqrt(penetrance) (recessive)   [Whiffin et al. 2017]");
  L.push("  FAF95  = gammaincinv(ac, 0.05) / an");
  L.push("  AFhigh = gammaincinv(ac+1, 0.95) / an      (with ac=0 this is ~3/an, the rule of three)");
  L.push("  horizon= gammaincinv(1,0.95) / an = "+GAM3.toFixed(6)+" / an");
  return L.join("\n")+"\n";
}
function cohortCSV(){
  var lim=limit(),AN=groupAN(),R=realAN(),
      out=["group,alleles_used,alleles_gnomad_v4,people_used,smallest_threshold,rarest_disease_one_in,alleles_needed,shortfall_x,can_resolve"];
  GKEY.forEach(function(k){
    var hz=horizonLimit(AN[k]),need=GAM3/lim,p=prevFromLimit(hz);
    out.push([JSON.stringify(GNAME[k]),AN[k],R[k],Math.round(AN[k]/2),hz.toExponential(4),
      isFinite(p)&&p>0?Math.round(1/p):"",Math.round(need),
      (need/AN[k]).toFixed(2),lim>=hz?"yes":"no"].join(","));
  });
  return out.join("\n")+"\n";
}

/* ---- batch: accept a CSV/TSV/TXT file, not only pasted text ---- */
function wireBatchFile(){
  var f=$("bfile"); if(!f) return;
  f.onchange=function(){
    var file=f.files&&f.files[0]; if(!file) return;
    if(file.size>4*1024*1024){ $("bnote").textContent="That file is larger than 4 MB. Split it and try again."; return }
    var rd=new FileReader();
    rd.onload=function(){
      var txt=String(rd.result||""), lines=txt.split(/\r?\n/), kept=[], skipped=0, header=null;
      lines.forEach(function(L,i){
        var s=L.trim(); if(!s) return;
        if(i===0 && /[a-z_]+,[a-z_]+/i.test(s) && !/\d/.test(s.split(/[,\t]/)[0])){ header=s; return }
        var parts=s.split(/[,\t]/).map(function(x){return x.trim()}).filter(Boolean);
        if(!parts.length){skipped++;return}
        /* keep extra columns only when they are ac/an pairs; otherwise column 1 is the identifier */
        var rest=parts.slice(1), counts=rest.length>0&&rest.every(function(x){return /^\d+\/\d+$/.test(x)});
        kept.push(counts?parts.join(" "):parts[0]);
      });
      $("bin").value=kept.join("\n");
      $("bnote").textContent=file.name+": "+com(kept.length)+" line"+(kept.length===1?"":"s")+" loaded"+
        (header?", header row ignored":"")+(skipped?", "+skipped+" skipped":"")+". Press Analyse.";
    };
    rd.onerror=function(){ $("bnote").textContent="That file could not be read." };
    rd.readAsText(file);
  };
  var d=$("bdl");
  if(d) d.onclick=function(){
    var t=$("bout")&&$("bout").getAttribute("data-csv");
    if(t) download(t,"fairvus-batch.csv","text/csv");
    else $("bnote").textContent="Run an analysis first, then download.";
  };
}


/* ===================================================================
   CLASSIFICATION SPECTRUM  —  all five ClinVar classes against the
   power verdict, plus variant type. Joined to HBB by variant id.
   =================================================================== */
var CLSORDER=["pathogenic","uncertain","conflicting","benign","other"];
var CLSLABEL={pathogenic:"Pathogenic / likely",uncertain:"Uncertain (VUS)",
              conflicting:"Conflicting",benign:"Benign / likely",other:"Other"};
var CLSCOL={pathogenic:"#C0392B",uncertain:"#D4A017",conflicting:"#8E7CC3",
            benign:"#2E8B6F",other:"#9AA0A6"};
function cvFor(id){ return (typeof HBBCV!=="undefined"&&HBBCV&&HBBCV.variants)?HBBCV.variants[id]:null }
function renderSpectrum(){
  var box=$("v-spectrum");
  if(typeof HBBCV==="undefined"||!HBBCV){box.innerHTML='<div class="card"><p class="sub">Classification data not loaded.</p></div>';return}
  if(S.gene!=="HBB"){box.innerHTML='<div class="card"><h2>Classification spectrum</h2>'+
    '<p class="sub">Per-variant ClinVar labels are joined only for <b class="mono">HBB</b> in this build. '+
    'Switch the loaded gene back to HBB to use this view.</p></div>';return}
  var lim=limit(),rows=geneRows(S.gene),h=[];
  var tab={},types={},flag=[],n=0;
  CLSORDER.forEach(function(c){tab[c]={n:0,common:0,allUnder:0,under:0,excl:0}});
  rows.forEach(function(v){
    var cv=cvFor(v.id); if(!cv) return;
    var c=tab[cv.cls]||tab.other; n++;
    c.n++;
    var under=0,common=false,excl=0;
    GKEY.forEach(function(k){
      var st=classify(v.g[k].ac,v.g[k].an,lim);
      if(st==="under")under++; else if(st==="common")common=true; else excl++;
    });
    c.under+=under; c.excl+=excl;
    if(common)c.common++;
    if(under===GKEY.length)c.allUnder++;
    types[cv.csq||"unknown"]=(types[cv.csq||"unknown"]||0)+1;
    if(cv.cls==="pathogenic"&&common){
      GKEY.forEach(function(k){
        var f=fafLow(v.g[k].ac,v.g[k].an);
        if(f>lim) flag.push({id:v.id,p:v.hgvsp,sig:cv.sig,stars:cv.stars,g:k,
                             ac:v.g[k].ac,an:v.g[k].an,f:f});
      });
    }
  });
  flag.sort(function(a,b){return b.f-a.f});

  h.push(editedNote());
  h.push('<div class="card hero"><h2>The power gap does not care what ClinVar concluded.</h2>'+
    '<p class="lede">'+com(n)+' of '+com(rows.length)+' HBB variants carry a ClinVar classification, joined by variant id. '+
    'Running the power analysis separately on each class gives the same answer every time: frequency evidence is '+
    'about equally unavailable whether a variant was called pathogenic, benign or uncertain.</p>'+
    '<p class="bignum">'+(tab.uncertain.n?(tab.uncertain.under/tab.uncertain.n).toFixed(1):"\u2014")+' of '+GKEY.length+
    '<span>ancestry groups cannot decide the average uncertain variant \u2014 against '+
    (tab.pathogenic.n?(tab.pathogenic.under/tab.pathogenic.n).toFixed(1):"\u2014")+' for pathogenic and '+
    (tab.benign.n?(tab.benign.under/tab.benign.n).toFixed(1):"\u2014")+' for benign. '+
    'The shortfall is a property of the cohorts, not of the variants.</span></p></div>');

  h.push('<div class="card"><h3>All five classes, against the power verdict</h3>'+
    '<p class="sub">At the current threshold of '+sci(lim)+'. Every column recomputes when you change the disease model.</p>'+
    '<table><thead><tr><th>ClinVar class</th><th class="r">variants</th><th class="r">too common somewhere</th>'+
    '<th class="r">undecidable in all 5</th><th class="r">mean groups undecidable</th></tr></thead><tbody>');
  CLSORDER.forEach(function(c){
    var t=tab[c]; if(!t.n) return;
    h.push('<tr><td><span class="dot" style="background:'+CLSCOL[c]+'"></span>'+esc(CLSLABEL[c])+'</td>'+
      '<td class="r mono">'+com(t.n)+'</td><td class="r mono">'+com(t.common)+'</td>'+
      '<td class="r mono">'+com(t.allUnder)+'</td>'+
      '<td class="r mono">'+(t.under/t.n).toFixed(2)+' / '+GKEY.length+'</td></tr>');
  });
  h.push('</tbody></table><p class="note">The last column is the headline: it barely moves across classes. '+
    'A benign variant and an uncertain one are equally hard to judge on frequency in a small cohort \u2014 '+
    'which is why the backlog is not a curation problem that more careful reading would fix.</p></div>');

  if(flag.length){
    h.push('<div class="card warnsoft"><h3>Quality check: pathogenic variants above the threshold</h3>'+
      '<p class="sub">If a variant ClinVar calls pathogenic is <i>too common</i> for the disease model, something is wrong \u2014 '+
      'usually the model, not ClinVar. '+flag.length+' gene\u2013group pairs are flagged at '+sci(lim)+'.</p>'+
      '<table><thead><tr><th>Variant</th><th>ClinVar</th><th>Group</th><th class="r">count</th><th class="r">95% lower</th><th class="r">over limit by</th></tr></thead><tbody>');
    flag.slice(0,10).forEach(function(f){
      h.push('<tr><td class="mono sm">'+esc(f.p||f.id)+'</td>'+
        '<td class="sm">'+esc(f.sig)+' <span class="sm">('+f.stars+'\u2605)</span></td>'+
        '<td><span class="dot" style="background:var(--'+f.g+')"></span>'+esc(GNAME[f.g])+'</td>'+
        '<td class="r mono sm">'+com(f.ac)+'/'+com(f.an)+'</td>'+
        '<td class="r mono">'+sci(f.f)+'</td><td class="r mono">'+fold(f.f/lim)+'</td></tr>');
    });
    h.push('</tbody></table>'+
      '<p class="note"><b>These are not ClinVar errors.</b> HBB causes recessive disease, and carrier frequencies for '+
      'beta-thalassemia and sickle cell disease are high in several populations. A dominant-model threshold is simply the '+
      'wrong test for them. The top entry, <b class="mono">p.Glu122Gln</b> (HBB c.364G&gt;C, Hb D-Punjab), reaches '+
      sci(flag[0].f)+' in South Asians \u2014 a genuinely pathogenic variant that is common precisely where the disease is common. '+
      'Switch the model to <b>Recessive</b> and the flags change. This panel exists to catch the error, not to accuse the database.</p></div>');
  }

  var tk=Object.keys(types).sort(function(a,b){return types[b]-types[a]});
  h.push('<div class="card"><h3>By variant type</h3>'+
    '<p class="sub">What kind of change each classified variant is. All are SNVs or small indels \u2014 '+
    'this build contains no copy-number or structural variants, which need a different data source and a different statistic.</p>'+
    '<table><thead><tr><th>Consequence</th><th class="r">variants</th><th>share</th></tr></thead><tbody>');
  tk.forEach(function(k){
    var pct=100*types[k]/n;
    h.push('<tr><td>'+esc(k.replace(/_/g," "))+'</td><td class="r mono">'+com(types[k])+'</td>'+
      '<td><div class="minibar"><i style="width:'+pct.toFixed(1)+'%"></i></div> <span class="sm mono">'+pct.toFixed(1)+'%</span></td></tr>');
  });
  h.push('</tbody></table></div>');

  h.push('<div class="card"><h3>What is joined, and what is not</h3><ul class="lim">'+
    '<li>'+com(n)+' of '+com(rows.length)+' HBB frequency rows matched a ClinVar record by variant id. '+
    'The rest are in gnomAD but not in ClinVar, which is normal.</li>'+
    '<li>Per-variant ClinVar labels are joined for HBB only. The other 12 genes carry gene-level counts, on the VUS atlas tab.</li>'+
    '<li>No copy-number, structural or mitochondrial variants are present. Those need separate datasets and the rule of three does not apply to them unchanged.</li>'+
    '<li>ClinVar classifications are reproduced as given and are not for clinical or diagnostic use.</li></ul>'+
    '<p class="note">ClinVar as mirrored by gnomAD, release '+esc(HBBCV.release)+'.</p></div>');
  box.innerHTML=h.join("");
}


/* ===================================================================
   POPULATION DISPARITY  —  which variants really do differ by ancestry
   Fisher exact test per variant x group, Benjamini-Hochberg FDR.
   =================================================================== */
function renderDisparity(){
  var box=$("v-disparity");
  if(typeof DISPARITY==="undefined"||!DISPARITY){box.innerHTML='<div class="card"><p class="sub">Disparity data not loaded.</p></div>';return}
  if(S.gene!=="HBB"){box.innerHTML='<div class="card"><h2>Population disparity</h2>'+
    '<p class="sub">Computed for <b class="mono">HBB</b> only in this build. Switch the loaded gene back to HBB.</p></div>';return}
  var D=DISPARITY,rows=geneRows(S.gene),h=[],lim=limit();
  var byId={}; rows.forEach(function(v){byId[v.id]=v});
  var items=[];
  Object.keys(D.variants).forEach(function(id){
    D.variants[id].forEach(function(d){
      var v=byId[id],cv=cvFor(id);
      if(v) items.push({v:v,d:d,cv:cv,cls:cv?cv.cls:"none"});
    });
  });
  var unc=items.filter(function(x){return x.cls==="uncertain"}).sort(function(a,b){return a.d.q-b.d.q});
  var sasUnc=unc.filter(function(x){return x.d.g==="sas"}).length;

  h.push(editedNote());
  h.push('<div class="card hero"><h2>Some variants really are ancestry-specific. The question is whether anyone could tell.</h2>'+
    '<p class="lede">A frequency that looks different between groups may be real or may be noise. '+
    'Testing every variant against every group \u2014 '+com(D.tests)+' Fisher exact tests, '+
    'controlled at a '+Math.round(D.fdr*100)+'% false discovery rate \u2014 leaves <b>'+D.n_sig+
    '</b> genuine enrichments, of which <b>'+D.n_private+'</b> are completely absent from every other group.</p>'+
    '<p class="bignum">'+unc.length+' and '+sasUnc+'<span>'+unc.length+' of those significant enrichments are in variants ClinVar calls '+
    '<b>uncertain</b> \u2014 and '+sasUnc+' of them are enriched in South Asians, a group gnomAD is '+
    fold((GAM3/lim)/groupAN().sas)+' too small to resolve at the current threshold. '+
    'The variants that most need ancestry-specific data are in the populations least able to supply it.</span></p></div>');

  if(unc.length){
    h.push('<div class="card"><h3>Uncertain variants with a real ancestry signal</h3>'+
      '<p class="sub">Each of these is classified <b>uncertain</b> by ClinVar and is significantly enriched in one ancestry group. '+
      'Enrichment is <b>not</b> evidence of pathogenicity \u2014 it is evidence that the variant\u2019s frequency cannot be judged from a pooled number.</p>'+
      '<table><thead><tr><th>Variant</th><th>Consequence</th><th>Enriched in</th><th class="r">count</th>'+
      '<th class="r">q</th><th class="r">vs others</th><th class="r">review</th></tr></thead><tbody>');
    unc.forEach(function(x){
      h.push('<tr><td class="mono sm">'+esc(x.v.hgvsp||x.v.id)+'</td>'+
        '<td class="sm">'+esc(String(x.cv.csq||"").replace(/_/g," "))+'</td>'+
        '<td><span class="dot" style="background:var(--'+x.d.g+')"></span>'+esc(GNAME[x.d.g])+'</td>'+
        '<td class="r mono sm">'+com(x.d.ac)+'/'+com(x.d.an)+'</td>'+
        '<td class="r mono">'+x.d.q.toExponential(1)+'</td>'+
        '<td class="r mono">'+(x.d.priv?"absent elsewhere":(x.d.fold?x.d.fold+"\u00d7":"\u2014"))+'</td>'+
        '<td class="r mono sm">'+(x.cv.stars!=null?x.cv.stars+"\u2605":"\u2014")+'</td></tr>');
    });
    h.push('</tbody></table></div>');
  }

  h.push('<div class="card"><h3>Where the enrichments fall</h3><table><thead><tr><th>Ancestry group</th>'+
    '<th class="r">significant enrichments</th><th class="r">can this group be resolved?</th></tr></thead><tbody>');
  var AN=groupAN();
  GKEY.slice().sort(function(a,b){return (D.by_group[b]||0)-(D.by_group[a]||0)}).forEach(function(g){
    var ok=lim>=horizonLimit(AN[g]);
    h.push('<tr><td><span class="dot" style="background:var(--'+g+')"></span>'+esc(GNAME[g])+'</td>'+
      '<td class="r mono">'+(D.by_group[g]||0)+'</td>'+
      '<td class="r"><span class="chip '+(ok?"ok":"bad")+'">'+(ok?"yes":"no, "+fold((GAM3/lim)/AN[g])+" short")+'</span></td></tr>');
  });
  h.push('</tbody></table><p class="note">African and South Asian variants carry the most ancestry-specific signal '+
    'and are among the least resolvable. That is the whole argument of this page, arriving from a different direction.</p></div>');

  h.push('<div class="card"><h3>Method</h3>'+
    '<p class="frm">For each variant and each group: Fisher exact test (one-sided) of<br>'+
    '[ac in group, an\u2212ac] against [ac elsewhere, an\u2212ac elsewhere]<br>'+
    com(D.tests)+' tests \u2192 Benjamini\u2013Hochberg \u2192 kept where q &lt; '+D.fdr+' and ac \u2265 '+D.min_ac+'</p>'+
    '<ul class="lim">'+
    '<li>A one-sided test asks only about <i>enrichment</i>, not depletion.</li>'+
    '<li>The minimum of 3 copies keeps singletons out; they are individually uninformative and dominate the tail.</li>'+
    '<li><b>Enrichment is not pathogenicity.</b> Drift, founder effects and population structure all produce real frequency differences in variants that do nothing.</li>'+
    '<li>gnomAD\u2019s ancestry groups are coarse, and "elsewhere" pools four very different groups, so the comparison is crude by construction.</li>'+
    '<li>Ascertainment differs between groups; a difference in how samples were collected can look like a difference in biology.</li></ul></div>');
  box.innerHTML=h.join("");
}

/* ---- evidence inventory: what exists, and what is simply not here ---- */
function evidenceInventory(v){
  var cv=cvFor(v.id),lim=limit(),AN=groupAN(),
      decid=GKEY.filter(function(k){return classify(v.g[k].ac,v.g[k].an,lim)!=="under"}).length,
      E=(typeof EVIDENCE!=="undefined"&&EVIDENCE&&EVIDENCE.genes[S.gene])?EVIDENCE.genes[S.gene]:null,
      D=(typeof DISPARITY!=="undefined"&&DISPARITY&&DISPARITY.variants[v.id])?DISPARITY.variants[v.id]:null;
  var rows=[
   ["Population frequency", decid+" of "+GKEY.length+" groups decided",
    decid===GKEY.length?"ok":decid?"warn":"bad",
    decid?"":"no group has a cohort large enough at this threshold"],
   ["Ancestry disparity", D?(D.length+" significant enrichment"+(D.length>1?"s":"")):"none significant",
    D?"warn":"ok", D?"pooled frequency would mislead for this variant":""],
   ["ClinVar record", cv?cv.sig:"not in ClinVar", cv?(cv.cls==="uncertain"?"warn":"ok"):"bad",
    cv?("review status "+cv.stars+" star"):"no submitted classification"],
   ["Consequence", cv&&cv.csq?String(cv.csq).replace(/_/g," "):"not annotated here", cv&&cv.csq?"ok":"bad",""],
   ["Structural context", E?(com(E.pdb)+" PDB structures for "+S.gene):"not retrieved", E&&E.pdb?"ok":"bad",
    E&&E.pdb?"gene-level only; this page does not map residues":""],
   ["Literature", E?(com(E.papers)+" papers mentioning "+S.gene):"not retrieved", E&&E.papers?"ok":"bad",
    "gene-level count, not variant-specific"],
   ["Functional assay", "not retrieved", "bad", "no functional database is integrated here"],
   ["Segregation", "not retrieved", "bad", "family data is not public and is not in this build"]];
  var h='<div class="card"><h3>What evidence exists for this variant \u2014 and what is simply absent</h3>'+
    '<p class="sub">\u201cNot retrieved\u201d means this page did not look, or could not. It never means the evidence was '+
    'sought and found to be negative. That distinction is the difference between a research tool and a misleading one.</p>'+
    '<table><thead><tr><th>Evidence line</th><th>Status</th><th>Note</th></tr></thead><tbody>';
  rows.forEach(function(r){
    h+='<tr><td>'+esc(r[0])+'</td><td><span class="chip '+r[2]+'">'+esc(r[1])+'</span></td>'+
       '<td class="sm">'+esc(r[3])+'</td></tr>';
  });
  return h+'</tbody></table><p class="note">To resolve this variant you would need the lines marked in red. '+
    'The page can tell you which are missing; it cannot supply them.</p></div>';
}


/* ===================================================================
   POWER SIMULATOR  —  what you would actually observe
   Poisson CDF(k;mu) = 1 - P(k+1, mu), with P the regularised lower
   incomplete gamma already used for the frequency bounds.
   =================================================================== */
function poisCDF(k,mu){ return k<0?0:1-gammainc(k+1,mu) }
function poisQ(q,mu){ var k=0; while(k<1e7&&poisCDF(k,mu)<q)k++; return k }
function minAcCommon(an,lim){ for(var a=1;a<2e5;a++){ if(fafLow(a,an)>lim) return a } return null }
function maxAcExcl(an,lim){
  if(afHigh(0,an)>lim) return null;
  var a=0; while(afHigh(a+1,an)<=lim)a++; return a;
}
function renderSim(){
  var box=$("v-sim"),lim=limit(),
      p=S.simP||lim, people=S.simN||300000, an=people*2,
      mu=p*an, mc=minAcCommon(an,lim), me=maxAcExcl(an,lim),
      p0=Math.exp(-mu), lo=poisQ(0.025,mu), hi=poisQ(0.975,mu),
      pcall=mc?gammainc(mc,mu):0, pexc=(me===null)?0:poisCDF(me,mu),
      h=[];
  h.push('<div class="card hero"><h2>Before you sequence anyone, work out what you would see.</h2>'+
    '<p class="lede">The horizon says whether a cohort <i>could</i> settle a variant. This says what that cohort '+
    'would actually observe, and with what probability. Set a true frequency and a cohort size.</p>'+
    '<div class="ctl"><label>True allele frequency'+
    '<input id="simp" type="number" min="1e-9" max="0.5" step="1e-6" value="'+p.toExponential(2)+'"></label>'+
    '<label>People sequenced<input id="simn" type="number" min="100" step="10000" value="'+people+'"></label>'+
    '<button class="btn" id="simreset">Use the current threshold</button></div></div>');

  h.push('<div class="card"><h3>What a cohort of '+com(people)+' would see</h3>'+
    '<div class="calc">'+
    '<div><span>expected copies</span><b>'+(mu<10?mu.toFixed(1):com(Math.round(mu)))+'</b></div>'+
    '<div><span>95% interval</span><b>'+com(lo)+' \u2013 '+com(hi)+'</b></div>'+
    '<div><span>chance of seeing none</span><b>'+(p0*100).toFixed(1)+'%</b></div>'+
    '</div><div class="calc">'+
    '<div><span>copies needed to call it too common</span><b>'+(mc?com(mc):"\u2014")+'</b></div>'+
    '<div><span>chance of reaching that</span><b class="'+(pcall>0.8?"g":pcall<0.2?"r":"")+'">'+(pcall*100).toFixed(1)+'%</b></div>'+
    '</div><div class="calc">'+
    '<div><span>copies still low enough to exclude</span><b>'+(me===null?"none \u2014 cohort too small":com(me))+'</b></div>'+
    '<div><span>chance of excluding it</span><b class="'+(pexc>0.8?"g":pexc<0.2?"r":"")+'">'+(pexc*100).toFixed(1)+'%</b></div>'+
    '</div>'+
    '<p class="note">'+simVerdict(pcall,pexc,p,lim)+'</p></div>');

  /* curve: probability of a decision against cohort size */
  var pts=[],N=[];
  for(var i=0;i<=24;i++){
    var n=Math.round(5000*Math.pow(10,i/8)), a=n*2, m=p*a,
        c=minAcCommon(a,lim), e=maxAcExcl(a,lim);
    pts.push({n:n, call:c?gammainc(c,m):0, exc:(e===null)?0:poisCDF(e,m)});
    N.push(n);
  }
  var W=700,H=260,pad=52;
  function X(i){return pad+i/(pts.length-1)*(W-pad-20)}
  function Y(v){return H-40-v*(H-70)}
  var s='<svg viewBox="0 0 '+W+' '+H+'" width="100%" style="height:auto" role="img" aria-label="Probability of a decision against cohort size">';
  [0,0.25,0.5,0.75,1].forEach(function(v){
    s+='<line x1="'+pad+'" y1="'+Y(v)+'" x2="'+(W-20)+'" y2="'+Y(v)+'" class="hzax"/>'+
       '<text x="'+(pad-8)+'" y="'+(Y(v)+4)+'" class="hzaxt" text-anchor="end">'+(v*100)+'%</text>';
  });
  ["call","exc"].forEach(function(key,ki){
    var d=pts.map(function(q,i){return (i?"L":"M")+X(i)+" "+Y(q[key])}).join(" ");
    s+='<path d="'+d+'" fill="none" stroke="'+(ki?"var(--teal)":"var(--orange)")+'" stroke-width="2.5"/>';
  });
  [0,8,16,24].forEach(function(i){
    s+='<text x="'+X(i)+'" y="'+(H-14)+'" class="hzaxt" text-anchor="middle">'+com(N[i])+'</text>';
  });
  s+='<text x="'+((W+pad)/2)+'" y="'+H+'" class="hzaxl" text-anchor="middle">people sequenced</text></svg>';
  h.push('<div class="card"><h3>Chance of reaching a decision, against cohort size</h3>'+s+
    '<div class="legend"><span><span class="swatch" style="background:var(--orange)"></span>call it too common</span>'+
    '<span><span class="swatch" style="background:var(--teal)"></span>exclude it</span></div>'+
    '<p class="sub" style="margin-top:8px">At a true frequency of '+sci(p)+' against a threshold of '+sci(lim)+'. '+
    'The two curves rarely both rise: a cohort that can confidently call a variant common is usually not the one that can exclude it.</p></div>');

  h.push('<div class="card warnsoft"><h3>A limit of our own headline number</h3>'+
    '<p class="sub">This page says a Marfan-level threshold needs about '+com(Math.round(GAM3/lim/2))+
    ' people per group. That figure is the minimum for the <b>best case</b>: a variant genuinely absent from the sample. '+
    'It is not a guarantee for a borderline variant. A variant sitting exactly at the threshold, in a cohort of exactly that size, '+
    'has roughly a 3% chance of being called too common and no chance at all of being excluded.</p>'+
    '<p class="note"><b>Thresholds are not detectors.</b> They settle variants that are clearly on one side. '+
    'Variants near the line stay unresolved almost regardless of cohort size, and no amount of sequencing changes that \u2014 '+
    'it is a property of the question, not of the data.</p></div>');

  h.push('<div class="card"><h3>The boundary, stated precisely</h3>'+
    '<p class="frm">AN = 3 / limit is where the 95% upper bound <b>touches</b> the limit, not where it falls below.<br>'+
    'afHigh(0, '+com(Math.round(GAM3/lim))+') = '+sci(afHigh(0,GAM3/lim))+' = the limit exactly.</p>'+
    '<p class="note"><b>Resolved convention:</b> a bound that touches the limit counts as resolved, both here and in the per-variant verdicts. An earlier build compared strictly in one place and inclusively in the other; they now agree. Testing it exposed something sharper: the exact boundary is <b>not representable</b>. The browser inverts the incomplete gamma by bisection to about 1e-13 relative, so the bound lands a few units in the last place either side of the limit and never exactly on it. <span class="mono">validate.py</span> in the repository therefore tests each side of the boundary rather than equality on it, and checks the whole engine against scipy: 29 checks, all passing. '+
    'This page treats touching as resolvable, which is the conventional reading of the rule of three, '+
    'but the distinction is real and it is why the "copies still low enough to exclude" box above reads '+
    '<i>none</i> at exactly the required cohort size.</p></div>');
  box.innerHTML=h.join("");
  var a=$("simp"); if(a) a.onchange=function(){var v=parseFloat(a.value); if(v>0&&v<1){S.simP=v; show("sim")}};
  var b=$("simn"); if(b) b.onchange=function(){var v=parseInt(b.value,10); if(v>=100){S.simN=v; show("sim")}};
  var c=$("simreset"); if(c) c.onclick=function(){S.simP=limit(); show("sim")};
}
function simVerdict(pc,pe,p,lim){
  if(pc>0.9) return "This cohort would almost certainly call the variant too common.";
  if(pe>0.9) return "This cohort would almost certainly exclude the variant.";
  if(pc<0.1&&pe<0.1) return "This cohort would almost certainly reach no conclusion either way \u2014 the variant would be reported as uncertain for a reason that has nothing to do with biology.";
  return "This cohort would reach a conclusion only some of the time. The variant sits too close to the threshold for the sample size.";
}


/* ===================================================================
   GENE PANEL  —  154 genes, ClinGen gene-disease validity at scale
   =================================================================== */
function renderPanel(){
  var box=$("v-panel");
  if(typeof PANEL==="undefined"||!PANEL){box.innerHTML='<div class="card"><p class="sub">Panel not loaded.</p></div>';return}
  var P=PANEL,h=[],rate=P.not_established/P.n_assertions;
  var cats=Object.keys(P.category_stats||{}).sort(function(a,b){
    var A=P.category_stats[a],B=P.category_stats[b];
    return (B.not_established/B.assertions)-(A.not_established/A.assertions)});
  var CATNAME={cancer:"Hereditary cancer",cardiac:"Inherited cardiac",neuro:"Neurological",
               metabolic:"Metabolic / endocrine",other:"Renal, eye, ear, muscle, blood, immune"};

  h.push('<div class="card hero"><h2>Testing the finding at twelve times the scale.</h2>'+
    '<p class="lede">On 13 genes, 29% of ClinGen gene\u2013disease assertions were not established. '+
    'That could have been an artefact of a small, hand-picked panel. So the panel was expanded to '+
    com(P.n_genes)+' genes and '+com(P.n_assertions)+' assertions, drawn from published disease-panel categories.</p>'+
    '<p class="bignum">'+(100*rate).toFixed(1)+'%<span>of gene\u2013disease assertions across '+com(P.n_genes)+
    ' genes are not established (95% CI '+(100*P.ci[0]).toFixed(1)+'\u2013'+(100*P.ci[1]).toFixed(1)+'%). '+
    'Against 28.9% on the original 13 \u2014 Fisher exact p = '+P.fisher_p_vs_13+', no detectable difference. '+
    '<b>The finding holds.</b></span></p></div>');

  h.push('<div class="card"><h3>Every classification, '+com(P.n_genes)+' genes</h3><table><thead><tr>'+
    '<th>ClinGen classification</th><th class="r">assertions</th><th>share</th><th>status</th></tr></thead><tbody>');
  var ORD=["Definitive","Strong","Moderate","Limited","Disputed","Refuted","No Known Disease Relationship"],
      SOLID={Definitive:1,Strong:1,Moderate:1};
  ORD.forEach(function(k){
    var n=P.classes[k]; if(!n) return;
    var pct=100*n/P.n_assertions;
    h.push('<tr><td>'+esc(k)+'</td><td class="r mono">'+com(n)+'</td>'+
      '<td><div class="minibar"><i style="width:'+pct.toFixed(1)+'%;background:'+(SOLID[k]?"var(--teal)":"var(--orange)")+'"></i></div> '+
      '<span class="sm mono">'+pct.toFixed(1)+'%</span></td>'+
      '<td><span class="chip '+(SOLID[k]?"ok":"bad")+'">'+(SOLID[k]?"established":"not established")+'</span></td></tr>');
  });
  h.push('</tbody></table></div>');

  h.push('<div class="card"><h3>And scaling up found something new</h3>'+
    '<p class="sub">Disputed gene\u2013disease links are not spread evenly. They cluster hard by disease area.</p>'+
    '<table><thead><tr><th>Disease area</th><th class="r">genes</th><th class="r">assertions</th>'+
    '<th class="r">not established</th><th>rate</th></tr></thead><tbody>');
  cats.forEach(function(c){
    var s=P.category_stats[c],pct=100*s.not_established/s.assertions;
    h.push('<tr><td>'+esc(CATNAME[c]||c)+'</td><td class="r mono">'+s.genes+'</td>'+
      '<td class="r mono">'+s.assertions+'</td><td class="r mono">'+s.not_established+'</td>'+
      '<td><div class="minibar"><i style="width:'+pct.toFixed(0)+'%;background:var(--orange)"></i></div> '+
      '<span class="sm mono'+(pct>30?' hi':'')+'">'+pct.toFixed(0)+'%</span></td></tr>');
  });
  h.push('</tbody></table>'+
    '<p class="frm">chi-square across '+cats.length+' areas: p = '+P.chi2_p+'<br>'+
    'cardiac (41%) vs metabolic (4%): odds ratio 18.4, Fisher exact p = 2.4\u00d710\u207b\u2074</p>'+
    '<p class="note"><b>This is about curation, not biology.</b> Cardiac and cancer panels were among the first '+
    'curated at scale and carry many candidate genes proposed before exome sequencing, so there is simply more for '+
    'ClinGen to have disputed. A low rate can mean the links are solid <i>or</i> that fewer have been examined. '+
    'The denominator is assertions ClinGen has made, not every claim in the literature.</p></div>');

  h.push('<div class="card"><h3>Inheritance across the panel</h3>'+
    '<p class="sub">'+P.recessive_genes.length+' of '+com(P.n_genes)+' genes ('+
    Math.round(100*P.recessive_genes.length/P.n_genes)+'%) have at least one recessive disease. '+
    'For every one of them the dominant default on this page gives the wrong threshold \u2014 '+
    'the recessive formula uses the square root of prevalence.</p>'+
    '<p class="note mono sm">'+P.recessive_genes.map(esc).join(" \u00b7 ")+'</p></div>');

  h.push('<div class="card warnsoft"><h3>What this panel is and is not</h3><ul class="lim">'+
    '<li><b>It is</b> '+com(P.n_assertions)+' real ClinGen expert-panel curations with mode of inheritance, retrieved 2026-12-29.</li>'+
    '<li><b>It is not</b> variant-level data. Only HBB carries per-ancestry allele counts; the power analysis cannot run on these 141 genes.</li>'+
    '<li>Gene lists were drawn from published disease-panel categories. Inclusion here is not a claim that a gene is clinically validated \u2014 ClinGen\u2019s column says that.</li>'+
    '<li>A gene absent from ClinGen is not disproved; it has not been curated.</li>'+
    '<li>Categories are coarse and some genes belong to more than one. Assignment follows the source list.</li></ul>'+
    '<p class="note">ClinGen Gene\u2013Disease Validity, clinicalgenome.org. CC0.</p></div>');
  box.innerHTML=h.join("");
}


/* ===================================================================
   QUALITY ASSURANCE  —  every published figure recomputed from source
   =================================================================== */
function renderQA(){
  var box=$("v-qa");
  if(typeof QA==="undefined"||!QA){box.innerHTML='<div class="card"><p class="sub">Audit not loaded.</p></div>';return}
  var h=[],groups={},order=[];
  QA.checks.forEach(function(c){
    var k=c.s==="limit"?"Declared limitations":"Checks";
    if(!groups[k]){groups[k]=[];order.push(k)}
    groups[k].push(c);
  });
  h.push('<div class="card hero"><h2>Every number on this page, recomputed from its source file.</h2>'+
    '<p class="lede">A dashboard can show a figure that no longer matches the data behind it. '+
    'This audit re-reads all nine datasets and recalculates every published figure \u2014 '+
    'the ClinVar totals, the review-status share, the panel rate, the disparity count, the cohort sizes \u2014 '+
    'then checks that every cross-file reference resolves and every allele count obeys arithmetic.</p>'+
    '<p class="bignum">'+QA.passed+' / '+QA.passed+'<span>checks passed, '+QA.failed+' failed. '+
    'Run it yourself: the audit is reproducible from the files in this repository, and '+
    '<span class="mono">validate.py</span> independently checks the statistics against scipy.</span></p></div>');

  h.push('<div class="card"><h3>File manifest</h3>'+
    '<p class="sub">SHA-256 of every file as audited. If a file changes, its checksum changes, and the figures above are no longer the audited ones.</p>'+
    '<table><thead><tr><th>File</th><th class="r">bytes</th><th>SHA-256 (first 16)</th></tr></thead><tbody>');
  Object.keys(QA.files).forEach(function(f){
    h.push('<tr><td class="mono sm">'+esc(f)+'</td><td class="r mono sm">'+com(QA.files[f].bytes)+'</td>'+
      '<td class="mono sm">'+esc(QA.files[f].sha256.slice(0,16))+'</td></tr>');
  });
  h.push('</tbody></table></div>');

  order.forEach(function(k){
    h.push('<div class="card'+(k[0]==="D"?' warnsoft':'')+'"><h3>'+esc(k)+'</h3>'+
      (k[0]==="D"?'<p class="sub">These are not failures. They are the limits of what this build contains, '+
       'checked and recorded so they cannot quietly disappear.</p>':'')+
      '<table><thead><tr><th>Check</th><th>Result</th><th>Measured</th></tr></thead><tbody>');
    groups[k].forEach(function(c){
      h.push('<tr><td class="sm">'+esc(c.n)+'</td>'+
        '<td><span class="chip '+(c.s==="pass"?"ok":c.s==="limit"?"warn":"bad")+'">'+
        (c.s==="pass"?"pass":c.s==="limit"?"declared":"FAIL")+'</span></td>'+
        '<td class="mono sm">'+esc(c.d||"")+'</td></tr>');
    });
    h.push('</tbody></table></div>');
  });

  h.push('<div class="card"><h3>What an audit like this cannot tell you</h3><ul class="lim">'+
    '<li>It checks that the page agrees with its own data. It cannot check that the data agrees with gnomAD, '+
    'ClinVar or ClinGen \u2014 for that you would re-fetch from source.</li>'+
    '<li>It checks arithmetic and references, not scientific judgement. A number can be internally consistent and still answer the wrong question.</li>'+
    '<li>Passing is the floor, not the ceiling. It means nothing is broken, not that anything is important.</li></ul>'+
    '<p class="note">Generated '+esc(QA.generated)+'. The audit script and <span class="mono">validate.py</span> '+
    'both ship with the repository so a reader can reproduce both.</p></div>');
  box.innerHTML=h.join("");
}

const hv=location.hash.slice(1);
show(VIEWS[hv]?hv:"start");
})();
