"""E124. Document the search limits and compare assigned alternatives with E119."""
from collections import Counter
from screen import RAT,forms,read,table,H
from survey import W,AA

def main():
    models=forms()
    rows=[]
    chain=W+sum(AA[x] for x in RAT)
    for i,(name,s,ox,ac,mass) in enumerate(models+[('intact',RAT,0,0,chain),('intact_without_C_mod',RAT,0,0,chain-2*57.021464)]):
        charges=[z for z in range(2,6) if 350<=mass/z+H<=1400]
        rows.append([i,name,len(s),ox,ac,round(mass,6),int(7<=len(s) and mass<=4600),' '.join(map(str,charges))])
    table('eligibility','form part length ox ac neutral_Da length_mass_ok possible_charge',rows)
    old={r['sequence']:r for r in read('../aratpieces/alternatives')}
    hits=[r for r in read('hits')if r['status']=='direct'and r['isotope_shift']=='0'and 2<=int(r['charge'])<=5 and abs(float(r['selected_ppm']))<=5]
    names=sorted({(r['form'],r['study_sequence'])for r in hits})
    items=[]
    for form,seq in names:
        rr=[x for x in hits if x['form']==form and x['study_sequence']==seq]
        sel=[x for x in read('selection')if x['form']==form and x['assignment']==seq and x['role']=='A']
        previous=old.get(seq,{})
        items.append([form,seq,len(rr),sum(abs(float(r['selected_ppm']))<=4.5 for r in rr),
                      sum(abs(float(r['label_ppm']))<=5 for r in rr),len(set(r['run'] for r in rr)),len(sel),
                      previous.get('tested',''),previous.get('passed','')])
    table('alternatives','form assigned no_shift5 no_shift4_5 also_label5 runs selected E119_tested E119_passed',items)
if __name__=='__main__':main()
