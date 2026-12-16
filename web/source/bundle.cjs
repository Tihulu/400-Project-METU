const fs=require('fs'), k=require('katex'), hl=require('highlight.js/lib/core')
hl.registerLanguage("python",require('highlight.js/lib/languages/python'))
process.chdir(__dirname)
const src='node_modules/',dst='../'
let read=f=>fs.readFileSync(f,'utf8'), write=(f,d)=>fs.writeFileSync(dst+f,d)
let url=f=>"url(data:font/woff2;base64,"+fs.readFileSync(f).toString('base64')+") format('woff2')"
let typeStyles='',licenses=''
for (let fam of ['dm-sans','newsreader']){
 let where=src+'@fontsource-variable/'+fam+'/'
 for(let style of fam==='dm-sans'?['index']:['index','wght-italic']){
  let raw=read(where+style+'.css')
  typeStyles+=raw.replace(/url\(\.\/files\/(.*?)\) format\('woff2-variations'\)/g,(_,n)=>url(where+'files/'+n))
 }
 licenses+='\n'+fam+'\n'+read(where+'LICENSE')+'\n'
}
write('type.css',typeStyles)
let dist=src+'katex/dist/'
let styles=read(dist+'katex.min.css').replace(/url\((fonts\/[^)]+\.woff2)\)[^;}]+/g,(_,n)=>url(dist+n))
write('math.css',styles)
write('licenses.txt',licenses+'\nKaTeX\n'+read(src+'katex/LICENSE')+'\nHighlight.js\n'+read(src+'highlight.js/LICENSE'))
// The HTML and its dependencies can have different cache lifetimes on Pages.
// Change the URL only for assets whose actual bytes have changed.
const crypto=require('node:crypto')
function revision(name) {
  return crypto.createHash('sha256').update(fs.readFileSync(dst+name)).digest('hex').slice(0,16)
}
for(let page of ['reference','reference.tr']){
 let raw=read(page+'.in')
 raw=raw.replace(/(href|src)="(lab(?:-data)?\.js|(?:lab|math|type)\.css|stellar\.(?:js|css)|reference\.css)"/g,
    (_,attr,name)=>attr+'="'+name+'?v='+revision(name)+'"')
 raw=raw.replace(/\[\[tex:(.*?)\]\]/gs,(_,s)=>k.renderToString(s.trim(),{displayMode:true,throwOnError:true}))
 raw=raw.replace(/\[\[py:(.*?)\]\]/gs,(_,s)=>hl.highlight(s.trim(),{language:"python"}).value)
 write(page+'.html',raw)
}

// Build the study last so it can fingerprint the shared assets.
const python = process.env.PYTHON || (process.platform === 'win32' ? 'python' : 'python3')
require('node:child_process').execFileSync(python, ['build-home.py'], {stdio:'inherit'})
