import json, subprocess, csv
r=json.load(open('region.json'))['dna'].upper().translate(str.maketrans('ACTG','TGAC'))[::-1]
assert len(r)==249 and r[60:189]==json.load(open('human.json'))['dna'].translate(str.maketrans('ACTG','TGAC'))[::-1]
# Check the filter independently on test reads at all offsets, including the two edges.
tests=[]
for i in range(40,189):
 for j in [-1,12]:
  t=list(r[i:i+25]);t[j]='N' if j==12 else t[j];tests.append('N'*3+''.join(t)+'N'*23)
res=subprocess.run(['/tmp/linc-neuron-screen',r],input='\n'.join(tests+['N'*51])+'\n',text=True,capture_output=True,check=True)
assert [int(x.split()[0]) for x in res.stdout.splitlines()]==list(range(1,len(tests)+1))
print(len(tests),'positive tests and one negative test passed')
