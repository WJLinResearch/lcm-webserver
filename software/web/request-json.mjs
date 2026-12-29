// Bound network and JSON-body waits without changing requests, retries or results.
export async function requestJSON(path,options={},timeoutMs=90000){
 const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),timeoutMs);
 try{
  const reply=await fetch(path,{...options,signal:controller.signal});
  if(reply.status===429)return {reply,data:null};
  let data;
  try{data=await reply.json()}catch(error){
   if(error.name==='AbortError')throw error;
   throw new Error('LCM returned an incomplete response. Please retry.');
  }
  return {reply,data};
 }catch(error){
  if(error.name==='AbortError')throw new Error('LCM did not respond within '+Math.ceil(timeoutMs/1000)+' seconds. Check your connection and retry.');
  if(error instanceof TypeError)throw new Error('Could not connect to LCM. Check your connection and retry.');
  throw error;
 }finally{clearTimeout(timer)}
}
