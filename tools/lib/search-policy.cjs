'use strict';
const fs=require('node:fs/promises'),path=require('node:path');
const directives='noindex,nofollow,noarchive,nosnippet,noimageindex';
const meta='<meta name="robots" content="'+directives+'">';
const robots='# Public access is allowed so crawlers can read the noindex directives.\nUser-agent: *\nAllow: /\n';
const submission=/push\.zhanzhang\.baidu\.com\/push\.js|zz\.bdstatic\.com\/linksubmit\/push\.js|api\.indexnow\.org|www\.bing\.com\/indexnow/i;
const sitemap=relative=>/(?:^|\/)(?:baidu[-_])?sitemap(?:[-_.][^/]*)?\.(?:xml|txt|xml\.gz)$/i.test(relative);
function html(text){
 text=text.replace(/<meta\b[^>]*>/gi,tag=>{const match=/\bname\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s>]+))/i.exec(tag);return match&&/^(?:robots|googlebot(?:-news)?|bingbot|baiduspider)$/i.test(match[1]||match[2]||match[3])?'':tag;});
 text=text.replace(/<script\b[^>]*>[\s\S]*?<\/script\s*>/gi,tag=>submission.test(tag)&&tag.length<16000?'':tag);
 if(/<head\b[^>]*>/i.test(text))return text.replace(/<head\b[^>]*>/i,tag=>tag+meta);
 if(/<html\b[^>]*>/i.test(text))return text.replace(/<html\b[^>]*>/i,tag=>tag+'<head>'+meta+'</head>');
 if(/^\s*<!doctype\b[^>]*>/i.test(text))return text.replace(/^(\s*<!doctype\b[^>]*>)/i,tag=>tag+meta);
 return meta+text;
}
function validHtml(text){return html(text)===text||/<meta\s+name="robots"\s+content="noindex,nofollow,noarchive,nosnippet,noimageindex"\s*\/?>/i.test(text)&&!submission.test(text);}
async function patchDirectory(root){let count=0,removed=[];async function walk(dir,prefix=''){for(const entry of await fs.readdir(dir,{withFileTypes:true})){if(entry.name.startsWith('.'))continue;const file=path.join(dir,entry.name),relative=prefix+entry.name;if(entry.isSymbolicLink())throw Error('搜索收录策略拒绝链接文件');if(entry.isDirectory())await walk(file,relative+'/');else if(/\.html?$/i.test(relative)){const before=await fs.readFile(file,'utf8'),after=html(before);if(before!==after){await fs.writeFile(file,after);count++;}}else if(sitemap(relative)){await fs.unlink(file);removed.push(relative);}}}await walk(root);await fs.writeFile(path.join(root,'robots.txt'),robots);return{html:count,removedSitemaps:removed};}
async function assertDirectory(root){let count=0;async function walk(dir){for(const entry of await fs.readdir(dir,{withFileTypes:true})){if(entry.name.startsWith('.'))continue;const file=path.join(dir,entry.name);if(entry.isDirectory())await walk(file);else if(/\.html?$/i.test(entry.name)){if(!validHtml(await fs.readFile(file,'utf8')))throw Error('HTML 搜索收录保护缺失：'+file);count++;}else if(sitemap(entry.name))throw Error('Sitemap 不应进入发布产物：'+file);}}await walk(root);const text=await fs.readFile(path.join(root,'robots.txt'),'utf8');if(/Disallow\s*:\s*\//i.test(text)||!/^Allow:\s*\/\s*$/m.test(text)||/sitemap\s*:/i.test(text))throw Error('robots.txt 阻止爬虫读取 noindex 或含 Sitemap 提交');return count;}
function install(hexo){
 hexo.extend.filter.register('before_generate',()=>{
  for(const name of Object.keys(hexo.extend.generator.list()))if(/sitemap|indexnow|baidu.*submit/i.test(name))hexo.extend.generator.register(name,()=>[]);
  for(const key of ['baidu_push','baidu_url_submit','indexnow'])hexo.config[key]=false;
  if(Array.isArray(hexo.config.deploy))hexo.config.deploy=hexo.config.deploy.filter(d=>!/indexnow|baidu/i.test(d.type||''));
 },9999);
 hexo.extend.filter.register('after_render:html',html,9999);
 hexo.extend.filter.register('after_generate',async()=>{
  for(const relative of hexo.route.list()){
   if(sitemap(relative)){hexo.route.remove(relative);continue;}
   if(!/\.html?$/i.test(relative))continue;
   const chunks=[];for await(const chunk of hexo.route.get(relative))chunks.push(Buffer.from(chunk));
   hexo.route.set(relative,html(Buffer.concat(chunks).toString('utf8')));
  }
  hexo.route.set('robots.txt',robots);
 },9999);
 hexo.extend.filter.register('before_deploy',()=>assertDirectory(hexo.public_dir),9999);
}
module.exports={directives,meta,robots,html,validHtml,sitemap,patchDirectory,assertDirectory,install};
