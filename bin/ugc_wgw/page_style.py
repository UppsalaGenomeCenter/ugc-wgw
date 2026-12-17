"""The look of every HTML page the driver writes (the run report, the sample and cohort summaries, the ranking page):
the colour tokens of the light and the dark theme, the stylesheet shared by all pages, the theme switch and the
script for sorting, filtering and the theme. Self-contained: no web font, nothing from the network. The summary
pages add the side list and the section layout (summary.SUMMARY_CSS). See docs/guide/14-reading-the-pages.md.

Every colour a rule uses is a token, and every tint is computed here and written out as a plain colour, so the pages
need no CSS colour functions and look the same in an old browser."""
from __future__ import annotations


def _rgb(colour: str) -> tuple[int, int, int]:
    return int(colour[1:3], 16), int(colour[3:5], 16), int(colour[5:7], 16)


def mix(a: str, b: str, share: float) -> str:
    """`share` of colour a over colour b, as #rrggbb (what CSS color-mix(in srgb, a share, b) gives)."""
    return "#" + "".join(f"{round(x * share + y * (1 - share)):02x}" for x, y in zip(_rgb(a), _rgb(b)))


def _derive(t: dict[str, str]) -> dict[str, str]:
    """The tokens that follow from the base ones: the text and ground of a pass, warn and fail pill, the note's
    ground and edge, the row under the pointer, the see-through ground of a section bar."""
    out = dict(t)
    for name, ground in (("ok", 0.18), ("warn", 0.20), ("bad", 0.18)):
        out[f"{name}-fg"] = mix(t[name], t["fg"], 0.72)
        out[f"{name}-bg"] = mix(t[name], t["panel"], ground)
    out["note-bg"] = mix(t["m2"], t["panel"], 0.14)
    out["note-line"] = mix(t["m2"], t["panel"], 0.55)
    out["hover"] = mix(t["accent"], t["panel"], 0.09)
    r, g, b = _rgb(t["bg"])
    out["bar"] = f"rgba({r},{g},{b},.93)"
    return out


LIGHT = _derive({
    "bg": "#f4f2f7", "panel": "#fffeff", "fg": "#211a2e", "muted": "#675e78", "line": "#ddd6e7", "head": "#ece6f3", "zebra": "#faf8fc",
    "accent": "#6a2c91", "grid": "#e4ddec", "band-a": "#d9d0e5", "band-b": "#c6b9d8",
    "m1": "#6a2c91", "m2": "#d08a1e", "m3": "#3f8f7a", "m4": "#c2417a", "m5": "#4f6fc4", "m6": "#8e869c",
    "ok": "#2f8a55", "warn": "#c56a00", "bad": "#c42f45", "on-bad": "#ffffff", "lane": "#efeaf5", "iqr": "#ddd2ea"})
DARK = _derive({
    "bg": "#17121f", "panel": "#1f1929", "fg": "#ece6f4", "muted": "#a99fba", "line": "#362d45", "head": "#2a2236", "zebra": "#1c1625",
    "accent": "#c89bf0", "grid": "#342b42", "band-a": "#3a3049", "band-b": "#4d4061",
    "m1": "#c89bf0", "m2": "#f0b85a", "m3": "#6fcfb4", "m4": "#f07fae", "m5": "#8fa8f5", "m6": "#9a92a8",
    "ok": "#5fd08c", "warn": "#ffad4d", "bad": "#ff6b7f", "on-bad": "#17121f", "lane": "#261f31", "iqr": "#3a3049"})


def _tokens(t: dict[str, str]) -> str:
    return ";".join(f"--{k}:{v}" for k, v in t.items())


# light by default; dark when the system asks for it and the reader has not chosen light; either when the reader
# chose it with the switch (data-theme on <html>); always light on paper
TOKENS_CSS = (
    ":root{color-scheme:light;--font:system-ui,-apple-system,\"Segoe UI\",Roboto,\"Helvetica Neue\",Arial,sans-serif;"
    "--mono:ui-monospace,\"SF Mono\",Menlo,Consolas,\"DejaVu Sans Mono\",monospace;--nav:228px;--gutter:176px;" + _tokens(LIGHT) + "}\n"
    "@media (prefers-color-scheme:dark){:root:not([data-theme=light]){color-scheme:dark;" + _tokens(DARK) + "}}\n"
    ":root[data-theme=dark]{color-scheme:dark;" + _tokens(DARK) + "}\n"
    "@media print{:root:not([data-paper]){color-scheme:light;" + _tokens(LIGHT) + "}}\n")

CSS = TOKENS_CSS + """
*{box-sizing:border-box}
html{scroll-padding-top:12px}
body{margin:0;padding:24px 20px 56px;max-width:1280px;font:14px/1.45 var(--font);font-variant-numeric:tabular-nums;color:var(--fg);background:var(--bg);-webkit-font-smoothing:antialiased}
a{color:var(--accent);text-underline-offset:2px}
:focus-visible{outline:2px solid var(--accent);outline-offset:2px}
p{max-width:75ch}
h1{font-size:28px;line-height:1.1;font-weight:750;letter-spacing:-.02em;margin:6px 0 6px}
h2{font-size:19px;line-height:1.15;font-weight:750;letter-spacing:-.01em;margin:40px 0 10px;padding-top:16px;border-top:1px solid var(--line)}
h2 small{display:block;margin-top:3px;font-size:12px;font-weight:500;letter-spacing:0;color:var(--muted)}
h3{font-size:14px;font-weight:700;color:var(--accent);margin:22px 0 6px}
h4{font-size:12.5px;font-weight:600;color:var(--muted);margin:14px 0 4px}
code{font:11.5px var(--mono);background:var(--head);padding:0 3px;border-radius:2px;overflow-wrap:anywhere}
.muted{color:var(--muted)}.small{font-size:12px}.nw{white-space:nowrap}.who{min-width:13em}
ul.plain{padding-left:18px}ul.plain li{margin:2px 0}
.wrap{overflow-x:auto;max-width:100%}
td code{white-space:nowrap}
.example-note{margin:0 0 18px;padding:10px 14px;border:1px solid var(--note-line);border-radius:6px;background:var(--note-bg)}
.callout{padding:8px 12px;border-left:3px solid var(--muted);background:var(--head);border-radius:0 4px 4px 0;max-width:none}
.callout.warn{border-left-color:var(--warn);background:var(--warn-bg)}
.callout.fail{border-left-color:var(--bad);background:var(--bad-bg)}
.cards{display:flex;flex-wrap:wrap;gap:8px;margin:6px 0 10px}
.card{min-width:0;padding:7px 18px 8px;background:var(--panel);border:1px solid var(--line);border-radius:12px}
.card .muted{font-size:11.5px}
.card b{display:block;font-size:20px;font-weight:700;letter-spacing:-.01em}
table{border-collapse:separate;border-spacing:0;margin:8px 0;font-size:12px;background:var(--panel);border:1px solid var(--line);border-radius:6px;overflow:hidden}
th,td{padding:4px 7px;text-align:left;vertical-align:top;border-bottom:1px solid var(--line)}
tbody tr:last-child td{border-bottom:0}
th{background:var(--head);color:var(--muted);font-weight:700;vertical-align:bottom}
th.num,td.num{text-align:right}td.num{white-space:nowrap}
tr:nth-child(even) td{background:var(--zebra)}
tbody tr:hover td{background:var(--hover)}
tr[data-status=fail] td:first-child{box-shadow:inset 4px 0 var(--bad)}
tr[data-status=warn] td:first-child{box-shadow:inset 2px 0 var(--warn)}
table.sortable th{cursor:pointer;user-select:none}
table.sortable th:hover{color:var(--fg)}
table.sortable th[aria-sort]{color:var(--accent)}
table.sortable th[aria-sort=ascending]::after{content:"\\25B2";margin-left:3px;font-size:.8em}
table.sortable th[aria-sort=descending]::after{content:"\\25BC";margin-left:3px;font-size:.8em}
input.filter{margin:8px 0 4px;padding:6px 12px;width:320px;max-width:100%;font:inherit;font-size:12px;color:var(--fg);background:var(--panel);border:1px solid var(--line);border-radius:8px}
details{margin:6px 0;border-left:3px solid var(--band-a);padding-left:12px}
details>summary{cursor:pointer;padding:4px 0;font-weight:600;color:var(--accent)}
.status{display:inline-block;padding:1px 9px;border:1px solid transparent;border-radius:5px;font-size:11px;font-weight:700;white-space:nowrap}
.status-pass{color:var(--ok-fg);background:var(--ok-bg)}
.status-warn{color:var(--warn-fg);background:var(--warn-bg);border-color:var(--warn)}
.status-fail{color:var(--on-bad);background:var(--bad)}
.status-info{color:var(--muted);background:var(--head)}
.flag-fail{color:var(--bad-fg);font-weight:700}.flag-warn{color:var(--warn-fg);font-weight:600}.flag-pass{color:var(--ok-fg);font-weight:600}.flag-info{color:var(--muted)}
.kind-transient{color:var(--m5)}.kind-resource{color:var(--warn-fg)}.kind-input{color:var(--m1)}.kind-tool{color:var(--bad-fg)}
.run-success{color:var(--ok-fg)}.run-failed{color:var(--bad-fg);font-weight:700}.run-cancelled{color:var(--warn-fg)}.run-running,.run-submitted{color:var(--m5)}.run-superseded{color:var(--muted)}
svg text{fill:var(--muted)}svg line{stroke:var(--grid)}
svg.chart{max-width:100%;height:auto;font-family:var(--font)}
.theme-switch{display:flex;gap:2px;padding:2px;margin:0 0 14px;border:1px solid var(--line);border-radius:8px;background:var(--bg)}
.theme-switch.top{float:right;width:216px;margin:0 0 8px 16px}
.theme-switch button{flex:1;display:flex;align-items:center;justify-content:center;gap:4px;padding:6px 0;font:inherit;font-size:11.5px;line-height:1;color:var(--muted);background:transparent;border:0;border-radius:6px;cursor:pointer}
.theme-switch button svg{width:12px;height:12px;fill:none;stroke:currentColor;stroke-width:1.6}
.theme-switch button:hover{color:var(--fg)}
.theme-switch button[aria-pressed=true]{color:var(--fg);background:var(--panel);box-shadow:0 0 0 1px var(--line),0 1px 2px rgba(0,0,0,.08)}
button.dl{display:inline-block;margin:0 6px 8px 0;padding:1px 9px;font:inherit;font-size:11px;color:var(--muted);background:var(--panel);border:1px solid var(--line);border-radius:5px;cursor:pointer}
button.dl:hover{color:var(--fg);border-color:var(--muted)}
button.mark{margin:0 4px 0 0}button.mark.sel{color:var(--accent);border-color:var(--accent);font-weight:700}
tr.sel td{background:var(--hover)}
tr.sel td:first-child{box-shadow:inset 4px 0 var(--accent)}
input.pick{margin:4px 0 8px;padding:6px 12px;width:240px;max-width:100%;font:inherit;font-size:12px;color:var(--fg);background:var(--panel);border:1px solid var(--line);border-radius:8px}
@media (prefers-reduced-motion:reduce){*{transition:none!important;animation:none!important}}
@media print{.theme-switch,button.dl,input.pick,input.filter{display:none}}
"""

# In <head>, before the page draws: the theme the reader chose (a link from another page carries it as ?theme=, since
# some browsers keep a page's storage per file; else this browser's stored choice). Nothing set: the system's.
HEAD_JS = ("try{var m=location.search.match(/[?&]theme=(light|dark)/),p=m?m[1]:localStorage.getItem('ugc-wgw-theme');"
           "if(p==='light'||p==='dark')document.documentElement.setAttribute('data-theme',p)}catch(e){}")

THEME_SWITCH = (
    '<div class="theme-switch" role="group" aria-label="Colour theme">'
    '<button type="button" value="auto" aria-pressed="true" title="Follow the system setting">'
    '<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="6"/><path d="M8 2a6 6 0 0 1 0 12z" fill="currentColor"/></svg>Auto</button>'
    '<button type="button" value="light" aria-pressed="false" title="Light">'
    '<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="3"/><path d="M8 1v2M8 13v2M1 8h2M13 8h2M3 3l1.4 1.4M11.6 11.6 13 13M3 13l1.4-1.4M11.6 4.4 13 3"/></svg>Light</button>'
    '<button type="button" value="dark" aria-pressed="false" title="Dark">'
    '<svg viewBox="0 0 16 16"><path d="M13 10A6 6 0 0 1 6 3a6 6 0 1 0 7 7z"/></svg>Dark</button></div>')

JS = r"""
(function(){
/* ---- what the scripts of a page share: the page's query parameters (a choice lives in the address, so a link
   or a reload keeps it) and what a link to another page of the report carries (ugc.carry: the theme, the
   members' filter) ---- */
var ugc=window.ugc={carry:{},
  param:function(k){var m=location.search.match(new RegExp('[?&]'+k+'=([^&#]*)'));return m?decodeURIComponent(m[1].replace(/\+/g,' ')):null;},
  href:function(h,set){var i=h.indexOf('#'),frag=i<0?'':h.slice(i),rest=i<0?h:h.slice(0,i),j=rest.indexOf('?'),
    q=new URLSearchParams(j<0?'':rest.slice(j+1));
    for(var k in set){if(set[k]===null||set[k]===undefined||set[k]==='')q.delete(k);else q.set(k,set[k]);}
    var s=q.toString();return (j<0?rest:rest.slice(0,j))+(s?'?'+s:'')+frag;},
  setParam:function(k,v){var o={};o[k]=v;try{history.replaceState(null,'',ugc.href(location.pathname.split('/').pop()+location.search+location.hash,o));}catch(e){}}};

/* ---- theme: Auto leaves the choice to the stylesheet (the system setting); Light and Dark are kept in this
   browser and handed to the next page of the report in its link ---- */
var K='ugc-wgw-theme',root=document.documentElement,cur=root.getAttribute('data-theme');
if(cur!=='light'&&cur!=='dark')cur='auto';
function show(){document.querySelectorAll('.theme-switch button').forEach(function(b){b.setAttribute('aria-pressed',String(b.value===cur));});}
function setTheme(p){cur=p;if(p==='auto')root.removeAttribute('data-theme');else root.setAttribute('data-theme',p);
  try{if(p==='auto')localStorage.removeItem(K);else localStorage.setItem(K,p);}catch(e){}
  ugc.setParam('theme',p==='auto'?null:p);show();}
document.querySelectorAll('.theme-switch button').forEach(function(b){b.addEventListener('click',function(){setTheme(b.value);});});
if(cur!=='auto'){try{localStorage.setItem(K,cur);}catch(e){}}
show();
document.addEventListener('click',function(e){var a=e.target.closest?e.target.closest('a[href]'):null;if(!a)return;
  var h=a.getAttribute('href');if(/^(#|[a-z][a-z0-9+.-]*:|\/\/)/i.test(h)||!/\.html(\?|#|$)/.test(h))return;
  var set={theme:cur==='auto'?null:cur};for(var k in ugc.carry)set[k]=ugc.carry[k];
  a.setAttribute('href',ugc.href(h,set));});

/* ---- sortable tables. A cell's sort key: its data-v when the generator gave one; else a number when the whole cell
   is one ("3,971,501", "2.0 Mb", "648 kb", "99.93%", "31.4x", "6,274,552 (99.93%)") or a duration ("17m 27s",
   "2h 05m"); else its text, compared with digit runs as numbers. An empty cell or a dash sorts last either way.
   (parseFloat alone read "3,971,501" as 3 and "2.0 Mb" as less than "648 kb".) ---- */
var SORT_UNIT={k:1e3,m:1e6,g:1e9,t:1e12};
function sortKey(td){if(!td)return '';var v=td.getAttribute('data-v');if(v!==null&&v!==''&&!isNaN(+v))return +v;
  var t=td.textContent.trim();if(t===''||t==='–'||t==='-'||t==='NA')return '';
  var d=t.match(/^(?:(\d+)d ?)?(?:(\d+)h ?)?(?:(\d+)m ?)?(?:(\d+(?:\.\d+)?)s)?$/);
  if(d&&/[dhms]$/.test(t))return (+(d[1]||0))*86400+(+(d[2]||0))*3600+(+(d[3]||0))*60+(+(d[4]||0));
  var m=t.replace(/,(?=\d{3})/g,'').match(/^([-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?)\s*(?:([kMGT])i?(?:b|B|bp)|bp|B|%|x)?(?=$|\s|\()/);
  if(m){var n=parseFloat(m[1]);return m[2]?n*SORT_UNIT[m[2].toLowerCase()]:n;}return t.toLowerCase();}
document.querySelectorAll('table.sortable th').forEach(function(th){th.tabIndex=0;
  function sort(){var t=th.closest('table'),i=Array.from(th.parentNode.children).indexOf(th),b=t.tBodies[0],rows=Array.from(b.rows);
    var asc=th.getAttribute('aria-sort')!=='ascending',keys=new Map();rows.forEach(function(r){keys.set(r,sortKey(r.cells[i]));});
    th.parentNode.querySelectorAll('th').forEach(function(h){h.removeAttribute('aria-sort');});th.setAttribute('aria-sort',asc?'ascending':'descending');
    rows.sort(function(a,c){var x=keys.get(a),y=keys.get(c),nx=typeof x==='number',ny=typeof y==='number';
      if(x===''||y==='')return x===y?0:(x===''?1:-1);
      var d=nx&&ny?x-y:nx?-1:ny?1:x.localeCompare(y,undefined,{numeric:true});return asc?d:-d;});
    rows.forEach(function(r){b.appendChild(r);});}
  th.addEventListener('click',sort);th.addEventListener('keydown',function(e){if(e.key==='Enter'||e.key===' '){e.preventDefault();sort();}});});

/* ---- row filters ---- */
document.querySelectorAll('input.filter').forEach(function(inp){var t=inp.parentNode.querySelector('table');if(!t)return;
  inp.addEventListener('input',function(){var q=inp.value.toLowerCase();Array.from(t.tBodies[0].rows).forEach(function(r){
    r.hidden=q!==''&&r.textContent.toLowerCase().indexOf(q)<0;});});});

/* ---- downloads: every sortable table of three rows or more as tab-separated text (the rows shown, in the order
   shown), and the lists the page offers (button.dl with data-text) ---- */
function download(name,text){var a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'text/plain'}));a.download=name;
  document.body.appendChild(a);a.click();setTimeout(function(){URL.revokeObjectURL(a.href);a.remove();},0);}
var base=(location.pathname.split('/').pop()||'page').replace(/(\.summary)?\.html$/,'');
document.querySelectorAll('table.sortable').forEach(function(t,n){if(!t.tHead||t.tBodies[0].rows.length<3)return;
  var w=t.closest('.wrap')||t,sec=t.closest('section[id]'),b=document.createElement('button');
  b.type='button';b.className='dl';b.textContent='TSV';b.title='Save this table as tab-separated text (the rows shown, in the order shown)';
  b.addEventListener('click',function(){var rows=[Array.from(t.tHead.rows[0].cells)].concat(Array.from(t.tBodies[0].rows).filter(function(r){return !r.hidden;}).map(function(r){return Array.from(r.cells);}));
    download(base+'.'+(sec?sec.id.replace(/^sec-/,''):'table')+'.'+(n+1)+'.tsv',rows.map(function(r){return r.map(function(c){return c.textContent.replace(/\s+/g,' ').trim();}).join('\t');}).join('\n')+'\n');});
  w.parentNode.insertBefore(b,w.nextSibling);});
document.querySelectorAll('button.dl[data-text]').forEach(function(b){b.addEventListener('click',function(){download(b.dataset.file||(base+'.txt'),b.dataset.text);});});
})();
"""
