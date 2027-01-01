"""holm.py: the descriptive tests given in the text of draft 7 (Sections 3.1 to 3.6 and Appendix D; those of Section 3.2 that were fixed beforehand are in tests10.py), and what the method of Holm would leave of them.  p values from t/facts_b.txt, t/layers10.txt, t/rain10.txt, t/hvel.txt, t/thvel.txt."""
import re
F=open('t/facts_b.txt').read(); k={m[1].strip():float(m[2]) for m in re.finditer(r'(?m)^  (.{26}) p ([\d.]+), corrected',F)}
P={n:k[n] for n in ('strong','wall','slow','interval','interval strong','expectation 1','primary, new','share wind','share temperature','share vapor','char spec','moved','strong 3h','strong 3h exact')}
P.update({'primary':.0053,'layer 3-10 km':.0058,'layer 0.5-3 km':.0724,'layer 0-0.5 km':.5432,'rain range':.0152,'rain strong':.0066,'rain departure':.1827,'rain strong, ERF':.0161,'hourly velocities, less range':.0778,'  above 3 km':.0487,'  without the strong zone':.0037,'ERF, hourly velocities, less range':.0003,'  bound':.0021,'  bound, larger growth':.0233})
a=0
for i,(n,p) in enumerate(sorted(P.items(),key=lambda x:x[1])): a=max(a,min(1,(len(P)-i)*p)); print('%2d %-20s p %.4f, Holm %.3f'%(i+1,n,p,a))
print(len(P),'tests')
