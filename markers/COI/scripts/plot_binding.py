"""Render selected COI regions and an illustrative base comparison. Run in project root."""
import csv
import sys
from html import escape
from pathlib import Path
from xml.etree import ElementTree as ET

BASES = dict(A="A", T="T", C="C", G="G", Y="CT", R="AG", W="AT", S="CG",
             M="AC", K="GT", H="ACT", V="ACG", B="CGT", D="AGT", N="ACGT")
INK, MUTED, BLUE, TEAL = "#18394f", "#466378", "#225985", "#086b69"
OK, BAD = "#d8edf7", "#ffb67c"


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def selected():
    if "--preview" in sys.argv:
        rows = [dict(assay=t, trial=t) for t in ("trial064", "trial017", "trial002")]
    else:
        rows = list(read("sequences/selection.tsv"))
    prim = {r["assay"]:r for r in read("sequences/assays.tsv")}
    coords = {r["assay"]:r for p in ("results/ranked.tsv","sequences/refined.tsv") for r in read(p)}
    for r in rows:
        t = r["trial"]
        c = coords[t]
        x,y = int(c["x"]),int(c["y"])
        f,b = prim[t]["F"],prim[t]["R"]
        assert (c["F"],c["R"]) == (f,b) and 1 <= x < y <= 810
        yield r["assay"],x,y,f,b


class Plot:
    def __init__(self,w,h,title):
        self.items = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img">',
                      f'<title>{escape(title)}</title><rect width="100%" height="100%" fill="#f7fbff" rx="14"/>',
                      '<g font-family="Arial, PingFang SC, Microsoft YaHei, sans-serif">']
        self.text(24,38,title,25,INK,True)

    def text(self,x,y,s,size=15,color=INK,bold=False,anchor="start",italic=False):
        weight = "bold" if bold else "normal"
        style = "italic" if italic else "normal"
        self.items.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}" font-style="{style}">{escape(str(s))}</text>')

    def rect(self,x,y,w,h,fill,edge="none"):
        self.items.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{edge}" stroke-width="1.6"/>')

    def save(self,name):
        out = Path("figures", name+".svg")
        out.parent.mkdir(exist_ok=True)
        svg = "\n".join(self.items+["</g></svg>"])+"\n"
        ET.fromstring(svg)
        out.write_text(svg,encoding="utf-8")
        print(out)


def regions(pairs):
    p = Plot(1330,166+len(pairs)*84,"MiOyster  ·  COI 扩增区间")
    p.text(24,67,"参考序列  Magallana gigas  KJ855241.1     ·     COI 编码区坐标从 1 开始，含两端。箭头表示引物延伸方向。",16,MUTED)
    lo = (min(t[1] for t in pairs)-1)//50*50
    hi = (max(t[2] for t in pairs)+49)//50*50
    pos = lambda i: 270+(i-lo)*748/(hi-lo)
    p.text(24,113,"引物方案",16,INK,True)
    p.text(1080,113,"总长 / 去引物长度（bp）",16,INK,True)
    for i in range(lo,hi+1,50):
        p.text(pos(i),111,max(1,i),14,MUTED,False,"middle")
        p.rect(pos(i),119,1,84*len(pairs)+6,"#dae6ed")
    for j,(label,x,y,f,r) in enumerate(pairs):
        cy = 166+j*84
        p.text(24,cy+5,label,17,INK,True)
        a,b,c,d = pos(x-1),pos(x-1+len(f)),pos(y-len(r)),pos(y)
        p.rect(b,cy-5,c-b,10,"#b4d9dd")
        for u,v,color,title in [(a,b,TEAL,f"F   {x}–{x+len(f)-1}"),(d,c,BLUE,f"R   {y}–{y-len(r)+1}")]:
            mid = v-10 if u<v else v+10
            p.items.append(f'<path fill="{color}" d="M {u} {cy-9} H {mid} V {cy-14} L {v} {cy} L {mid} {cy+14} V {cy+9} H {u} Z"/>')
            p.text((u+v)/2,cy-19,title,14,color,True,"middle")
        p.text(1080,cy+6,f"{y-x+1}   /   {y-x+1-len(f)-len(r)}",18,INK,True)
    p.text(24,144+84*len(pairs),"浅色区为去除两端引物后的参考片段。长度不含接头与标签。",15,MUTED)
    p.save("amplicon_regions")


def matching(pairs):
    meta = {r["accession"]:r for r in read("data/manifest.tsv")}
    groups = ["WP","Atlantic","extension"]
    labels = sorted({(groups.index(r["group"]),r["label"]) for r in meta.values() if r["group"] in groups})
    refs = {name:[] for _,name in labels}
    for row in read("data/projected.tsv"):
        a = row["accession"]
        m = meta[a]
        if m["label"] not in refs or float(row["identity"]) < .66: continue
        priority = ({"complete":0,"assembly":1,"fragment":2}[m["layer"]],not a.startswith("NC_"),-int(row["covered"]),a)
        refs[m["label"]].append((priority,a,row["aligned"]))
    for values in refs.values():
        values.sort()
    cell = 19
    left = 366
    right = left+cell*max(len(t[3]) for t in pairs)+32
    count = right+cell*max(len(t[4]) for t in pairs)+30
    width = count+170
    stride = 112+24*len(labels)
    p = Plot(width,161+stride*len(pairs),"MiOyster  ·  COI 引物与代表序列的逐碱基匹配")
    p.text(24,67,"两端均按引物方向 5′ → 3′ 展示。每个窗口按物种选取一条全区间可评价记录，优先完整线粒体和 RefSeq。示例不代表物种覆盖率。",16,MUTED)
    for x,color,edge,title in [(24,OK,"none","IUPAC 兼容"),(190,BAD,"none","错配"),(298,"none",INK,"3′ 末三位")]:
        p.rect(x,84,18,16,color,edge)
        p.text(x+27,98,title)
    p.text(460,98,"WC2 要求每端最多 2 个错配，且各自 3′ 末三位兼容。",15,MUTED)
    for j,(label,x,y,f,r) in enumerate(pairs):
        top = 121+stride*j
        p.rect(18,top,width-36,33,"#e4eef4")
        p.text(25,top+23,f"{label}    ·    {x}–{y} bp",17,INK,True)
        p.text(left,top+23,"正向引物  F",16,TEAL,True)
        p.text(right,top+23,"反向引物  R",16,BLUE,True)
        p.text(count,top+23,"错配 F / R",14,INK,True)
        p.text(count+91,top+23,"WC2",14,INK,True)
        p.text(25,top+60,"物种",15,INK,True)
        p.text(230,top+60,"登录号",15,INK,True)
        for xx,primer,color in [(left,f,TEAL),(right,r,BLUE)]:
            for i,b in enumerate(primer):
                p.rect(xx+i*cell,top+40,cell-1,27,color)
                p.text(xx+i*cell+9,top+59,b,16,"white",True,"middle")
        passed = 0
        for i,(group,name) in enumerate(labels):
            yy = top+73+24*i
            p.text(25,yy+17,name,15,INK,False,"start",True)
            chosen = next(((a,s[x-1:y]) for _,a,s in refs[name] if set(s[x-1:y]) <= set("ACGT") and len(s)>=y),None)
            if chosen is None:
                p.text(230,yy+17,"无可评价记录",14,MUTED)
                continue
            a,s = chosen
            p.items.append(f'<a href="https://www.ncbi.nlm.nih.gov/nuccore/{a}" target="_blank">')
            p.text(230,yy+17,a,14,BLUE)
            p.items.append("</a>")
            mm = []
            valid = True
            for xx,primer,site in [(left,f,s[:len(f)]),(right,r,s[-len(r):].translate(str.maketrans("ACGT","TGCA"))[::-1])]:
                mismatch = []
                for k,(b,code) in enumerate(zip(site,primer)):
                    bad = b not in BASES[code]
                    if bad: mismatch.append(k)
                    p.rect(xx+k*cell,yy,cell-1,23,BAD if bad else OK)
                    p.text(xx+k*cell+9,yy+17,b,15,"#742b05" if bad else INK,bad,"middle")
                mm.append(len(mismatch))
                valid &= len(mismatch)<=2 and all(k<len(primer)-3 for k in mismatch)
            p.text(count+28,yy+17,f"{mm[0]} / {mm[1]}",15,INK,False,"middle")
            p.text(count+91,yy+17,"通过" if valid else "未通过",14,TEAL if valid else "#a23813",True)
            passed += valid
        for xx,primer in [(left,f),(right,r)]:
            p.rect(xx+(len(primer)-3)*cell-.5,top+72.5,3*cell,24*len(labels),"none",INK)
        print(label,"illustrative WC2",passed,"of",len(labels))
    p.text(25,134+len(pairs)*stride,"基于 KJ855241.1 同源坐标投影。点击登录号可查看原始记录。双链全序列扫描结果请查阅独立统计表。",15,MUTED)
    p.save("base_matching")


if __name__ == "__main__":
    pairs = list(selected())
    regions(pairs)
    matching(pairs)
