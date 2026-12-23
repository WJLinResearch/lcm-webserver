// Remote processing is enabled only by an explicit deployment configuration.
export async function loadAnalysisConfiguration(){
 const reply=await fetch('/classic/backend.json?v=rc2',{cache:'no-store'});
 if(!reply.ok)throw new Error('The upload processing configuration could not load. Please refresh.');
 const config=await reply.json();if(config.base_url==='/api/legacy')config.base_url=location.origin+'/api/legacy';
 if(config.mode==='browser')return {mode:'browser'};
 if(config.mode!=='server'||typeof config.base_url!=='string')throw new Error('Invalid upload processing configuration.');
 const url=new URL(config.base_url);
 if(url.username||url.password||url.search||url.hash)throw new Error('Invalid analysis server URL.');
 if(url.protocol!=='https:'&&!(url.protocol==='http:'&&['127.0.0.1','localhost'].includes(url.hostname)))throw new Error('The analysis server requires HTTPS.');
 return {mode:'server',base_url:url.href.replace(/\/$/,'')};
}
export async function analyzeOnServer(config,upload,options,identity,onProgress=()=>{}){
 if(config.mode!=='server')throw new Error('Server analysis is not configured.');
 const controller=new AbortController();const timer=setTimeout(()=>controller.abort(),90000);
 try{
  onProgress('Connecting to the analysis server…');
  const healthReply=await fetch(config.base_url+'/health',{signal:controller.signal,credentials:'omit',cache:'no-store'});
  if(!healthReply.ok)throw new Error('The analysis server is starting or unavailable. Please retry shortly.');
  let health;try{health=await healthReply.json();}catch{throw new Error('The analysis server is starting. Please retry shortly.');}
  if(health.api_version!==1||health.atlas_sha256!==identity||health.atlas_profiles!==480)throw new Error('The analysis server and website reference versions differ. Please refresh.');
  onProgress('Uploading CSV and calculating similarity…');
  const reply=await fetch(config.base_url+'/analyze',{method:'POST',headers:{'Content-Type':'application/json'},credentials:'omit',signal:controller.signal,
   body:JSON.stringify({csv:upload.text,options:{...options,species:document.getElementById('legacy-species').value,direction:document.getElementById('legacy-direction').value,reference_mode:document.getElementById('legacy-reference').value},atlas_sha256:identity})});
  let result;try{result=await reply.json();}catch{throw new Error('The analysis server returned an incomplete response. Please retry.');}
  if(!reply.ok)throw new Error(result.error||'Server analysis could not complete.');
  if(result.api_version!==1||result.processing!=='server'||result.atlas_sha256!==identity||!Array.isArray(result.results)||result.results.length!==480)throw new Error('The analysis response does not match this reference atlas.');
  return result;
 }catch(error){
  if(error.name==='AbortError')throw new Error('The analysis server did not respond within 90 seconds. Please retry; a free server may need time to wake up.');
  if(error instanceof TypeError)throw new Error('Could not connect to the analysis server. Check your connection and retry.');
  throw error;
 }finally{clearTimeout(timer);}
}
