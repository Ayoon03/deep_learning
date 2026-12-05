// Read-only browser rendering check, using an isolated headless Edge profile.
const fs=require('fs'), path=require('path'), {spawn}=require('child_process'), {pathToFileURL}=require('url');
const base=__dirname, out=path.join(base,'browser_validation'), profile=path.join(out,'cdp_profile');
fs.mkdirSync(profile,{recursive:true});
const stderr=fs.openSync(path.join(out,'cdp_browser.log'),'w');
const proc=spawn('C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',[
  '--headless=new','--no-first-run','--no-default-browser-check','--disable-background-networking',
  '--disable-sync','--allow-file-access-from-files','--use-angle=swiftshader','--enable-unsafe-swiftshader',
  '--remote-debugging-port=0','--window-size=1500,1000','--user-data-dir='+profile,'about:blank'
],{windowsHide:true,stdio:['ignore','ignore',stderr]});
const pause=ms=>new Promise(resolve=>setTimeout(resolve,ms));
let ws;
async function main(){
  const active=path.join(profile,'DevToolsActivePort');
  const deadline=Date.now()+30000;
  while(!fs.existsSync(active)){if(Date.now()>deadline)throw Error('Browser debugging port timeout');await pause(200);}
  const port=Number(fs.readFileSync(active,'utf8').split('\n')[0]);
  const target=await (await fetch(`http://127.0.0.1:${port}/json/new?${encodeURIComponent(pathToFileURL(path.join(base,'index.html')).href)}`,{method:'PUT'})).json();
  ws=new WebSocket(target.webSocketDebuggerUrl);await new Promise((res,rej)=>{ws.onopen=res;ws.onerror=rej});
  let counter=0;const pending=new Map();const errors=[];
  ws.onmessage=event=>{const data=JSON.parse(event.data);if(data.id&&pending.has(data.id)){const item=pending.get(data.id);pending.delete(data.id);data.error?item.reject(data.error):item.resolve(data.result);}else if(data.method==='Runtime.exceptionThrown')errors.push(data.params);};
  const send=(method,params={})=>new Promise((resolve,reject)=>{let id=++counter;pending.set(id,{resolve,reject});ws.send(JSON.stringify({id,method,params}));});
  await send('Runtime.enable');await send('Page.enable');
  let ready=false;
  for(let k=0;k<100;k++){
    const r=await send('Runtime.evaluate',{expression:'document.body && document.body.dataset.viewerReady',returnByValue:true});
    if(r.result.value==='true'){ready=true;break;}await pause(200);
  }
  if(!ready)throw Error('Viewer did not become ready');
  const check=await send('Runtime.evaluate',{expression:`JSON.stringify(DATA.map((d,i)=>{select.value=i;draw();return {label:d.label,ligand_atoms:viewer.getModel(1).selectedAtoms({}).length,residue_rows:document.querySelectorAll('#contactbox tbody tr').length,expected_residue_rows:d.contacts.length,ready:document.body.dataset.viewerReady};}))`,returnByValue:true});
  const checks=JSON.parse(check.result.value);
  if(checks.length!==20||checks.some(x=>x.ligand_atoms<10||x.residue_rows!==x.expected_residue_rows||x.ready!=='true'))throw Error('A candidate rendering check failed');
  await send('Runtime.evaluate',{expression:"select.value=0;draw();document.getElementById('pocketsection').scrollIntoView();",returnByValue:true});
  await pause(1800);
  const screen=await send('Page.captureScreenshot',{format:'png',captureBeyondViewport:false});
  fs.writeFileSync(path.join(out,'pocket_viewer.png'),Buffer.from(screen.data,'base64'));
  const result={complete:true,all_20_switches_passed:true,viewer_ready:true,browser_exceptions:errors.length,checks,checked_utc:new Date().toISOString()};
  fs.writeFileSync(path.join(out,'result.json'),JSON.stringify(result,null,2));
  console.log(JSON.stringify({complete:true,all_20_switches_passed:true,browser_exceptions:errors.length}));
  await send('Browser.close');ws.close();
}
main().catch(err=>{console.error(err);if(ws)ws.close();proc.kill();process.exitCode=1;});
