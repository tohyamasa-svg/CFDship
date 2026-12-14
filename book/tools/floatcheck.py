import subprocess,re,sys
pdf=sys.argv[1]
n=int(re.search(r'Pages:\s+(\d+)',subprocess.run(['pdfinfo',pdf],capture_output=True,text=True).stdout).group(1))
pages=[subprocess.run(['pdftotext','-f',str(i),'-l',str(i),pdf,'-'],capture_output=True,text=True).stdout for i in range(1,n+1)]
# body start: page with chapter-1 intro sentence
start=next(i for i,t in enumerate(pages,1) if '本章では，本書で船のまわり' in t.replace('\n',''))
cap={};ment={}
num=r'(\d+\.\d+)'
for i,t in enumerate(pages,1):
    if i<start: continue
    t=t.replace('\n',' ')
    for kind in ['図','表']:
        for m in re.finditer(kind+r'\s*'+num+r'\s*[:：]',t): cap.setdefault((kind,m.group(1)),i)
        for m in re.finditer(kind+r'\s*'+num+r'((?:\s*[，,～]\s*\d+\.\d+)*)(?!\s*[:：])',t):
            nums=[m.group(1)]+re.findall(num,m.group(2))
            if '～' in m.group(2):
                a,b=nums[0],nums[-1]; ch=a.split('.')[0]
                nums=[f'{ch}.{k}' for k in range(int(a.split('.')[1]),int(b.split('.')[1])+1)]
            for x in nums: ment.setdefault((kind,x),[]).append(i)
bad=0
for k,cp in sorted(cap.items(),key=lambda x:x[1]):
    body=ment.get(k,[])
    if not body: print('NO MENTION',k,'caption p',cp); bad+=1; continue
    first=min(body)
    if cp<first-0 and cp<first-1 or cp>first+1: print('FAR',k,'caption p',cp,'first mention p',first); bad+=1
print('body starts p',start,'checked',len(cap),'bad',bad)
