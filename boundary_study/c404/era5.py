import json,subprocess,numpy as np,os
A=(('Oregon',44.5,-128.),('west_Gulf',26.,-94.),('Carolina',32.,-75.5),('New_England',39.5,-69.)); os.makedirs('c404/era5',exist_ok=True)
for n,a,b in A:
    p=[(a,b),(a-.7,b-.8),(a-.7,b+.8),(a+.7,b-.8),(a+.7,b+.8)]; u='https://archive-api.open-meteo.com/v1/archive?latitude=%s&longitude=%s&start_date=2001-01-01&end_date=2020-12-31&hourly=precipitation&models=era5'%(','.join('%.2f'%x for x,_ in p),','.join('%.2f'%y for _,y in p))
    r=subprocess.run(['curl','-sS','-m','100','--compressed',u],capture_output=True).stdout
    try: j=json.loads(r); j=j if isinstance(j,list) else [j]; v=np.array([[np.nan if x is None else x for x in q['hourly']['precipitation']] for q in j],'f4'); np.savez('c404/era5/%s.npz'%n,t0=j[0]['hourly']['time'][0],p=v); print(n,v.shape,'first hour',j[0]['hourly']['time'][0],'mean per 12 h %.2f mm'%(np.nanmean(v)*12),flush=True)
    except Exception as e: print(n,'failed',r[:200],e,flush=True)
