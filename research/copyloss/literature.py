import csv,json,subprocess,urllib.parse
with open('literature.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['query','hits','url'])
    for q in ['DEL_CHRX_9329ACB2','DEL_CHRX_35C819A3','gnomAD-SV_v3_DEL_chrX_9329acb2','gnomAD-SV_v3_DEL_chrX_35c819a3','"2583000" AND "2590000" AND (Xp22 OR LINC03112)','"2515442" AND "2641583" AND (Xp22 OR LINC03112)','rs429358']:
        url='https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+urllib.parse.urlencode(dict(query=q,format='json',pageSize=1))
        result=json.loads(subprocess.check_output(['curl','-fsSL','--retry','2',url]))
        print(q,result['hitCount'])
        w.writerow([q,result['hitCount'],url])
