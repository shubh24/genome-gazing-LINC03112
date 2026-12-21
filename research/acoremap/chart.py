"""Render the observed changes and the idealized helix for E117."""
from math import pi,cos,sin
from source import HERE,read
from xml.sax.saxutils import escape


def render(folder=HERE):
    rows=read(folder/"sites.csv")
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 635" width="1160" height="635" role="img" aria-labelledby="title desc">',
         '<title id="title">Differences from the predicted human peptide in 323 mammal species</title>',
         '<desc id="desc">The 19 amino acids from position 19 through 37 match in 322 species. The snowshoe hare has three changes. The helix drawing shows no convincing signal for a conserved side.</desc>']
    dark="#16304A"
    grey="#4C6276"
    teal="#006F6A"
    rust="#9D361C"
    def rect(x,y,w,h,c,r=0):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{c}"/>')
    def label(x,y,s,size=16,weight=400,c=dark,align="start"):
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" font-weight="{weight}" text-anchor="{align}" fill="{c}">{escape(str(s))}</text>')
    rect(0,0,1160,635,"#F3F6F9")
    label(34,44,"Where do 323 mammals differ from the human prediction?",30,700)
    label(34,76,"Each bar counts species that differ from human A at one amino acid. Each species contributes one sequence.",19,400,grey)
    rect(25,95,1110,248,"white",13)
    step=24.5
    def x(i): return 78+step*(i-1)
    rect(x(19)-11.5,110,step*19-1,200,"#E4F4EF",6)
    label((x(19)+x(37))/2,157,"Positions 19–37",19,700,teal,"middle")
    for j in (0,10,20,30):
        y=250-j*4
        rect(59,y,1040,1,"#CED9E3")
        label(50,y+5,j,14,400,grey,"end")
    for i,r in enumerate(rows,1):
        count=int(r["changed"])
        if count:
            rect(x(i)-7,250-4*count,14,count*4,rust,1)
            label(x(i),244-4*count,count,15,700,rust,"middle")
        label(x(i),273,r["human"],17,700,rust if count else dark,"middle")
        label(x(i),294,i,13,400,grey,"middle")
    rect(x(11)-9,307,x(29)-x(11)+18,4,teal,2)
    label((x(11)+x(29))/2,332,"Possible membrane helix, positions 11–29",17,700,teal,"middle")
    rect(25,358,1110,257,"white",13)
    label(54,401,"322 of 323 species match all 19 positions",25,700)
    label(54,435,"The snowshoe hare differs at 19, 21 and 36.",19,400,rust)
    label(54,474,"The diagram shows the possible helix from one end.",18,400,grey)
    label(54,501,"Each step turns 100°. Orange shows a change in at least one species.",18,400,grey)
    label(54,528,"Positions 11 and 29 face the same direction in this model.",18,400,grey)
    label(54,576,"The comparison did not identify a conserved side.",21,700,teal)
    for i in range(11,30):
        a=(i-11)*100*pi/180.0-pi/2
        r=71 if i==29 else 103
        px,py=947+cos(a)*r,488+sin(a)*r
        alt=int(rows[i-1]["changed"])
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="15" fill="{rust if alt else "#E1EBF0"}"/>')
        label(px,py+5,i,14,700,"white" if alt else dark,"middle")
    label(947,492,"11–29",18,700,teal,"middle")
    (folder/"positions.svg").write_text("\n".join([*svg,"</svg>"])+"\n")


if __name__=="__main__":
    render()
