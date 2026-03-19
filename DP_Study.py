from abacusnbody.data.compaso_halo_catalog import CompaSOHaloCatalog
import numpy as np
import pandas as pd
from astropy.table import vstack
from scipy.spatial import cKDTree
from abacusnbody.data.read_abacus import read_asdf
import multiprocessing
import pickle
import time

start_time=time.time()

def readdata1(file_name):

    print('Reading DataP')

    data=read_asdf(file_name,load=['pos'])

    a=data['pos']+(Boxsize/2)

    del data

    return a #Returning only the neccessaey data

def readdata(file_name):

    print('Reading Data')

    clms=['id','npstartA','npstartB','npoutA','npoutB','N','x_L2com','r100_L2com']

    cat = CompaSOHaloCatalog(file_name, subsamples=dict(A=True,B=True,pos=True),cleaned=False,fields=clms)

    cat.halos['x_L2com']+=(cat.header['BoxSizeHMpc']/2)  #Correcting the box coordinates of halos and subsamples

    cat.subsamples['pos']+=(cat.header['BoxSizeHMpc']/2)  #Box Size taken from header file

    
    data1=cat.halos
    data2=cat.subsamples['pos']

    del cat

    return data1,data2 #Returning only the neccessaey data

def readdata3(file_name):

    print('Reading DataH')

    clms=['id']

    cat = CompaSOHaloCatalog(file_name,cleaned=False,fields=clms)

    data3=cat.header

    del cat

    return data3 #Returning only the neccessaey data

def multiprocess(filename):

    with multiprocessing.Pool(processes=No_process) as pool:
        result=pool.map(readdata,filename)

    subsamples1=[]

    for i in range(n):

        subsamples1.append(result[i][1])

    halos1=[]

    for i in range(n):

        halos1.append(result[i][0])

    del result

    return halos1,subsamples1

def multiprocess0(filename):

    with multiprocessing.Pool(processes=No_process) as pool:
        result=pool.map(readdata1,filename)

    return result

def function(Halos):

    i=int((length.index(len(Halos)))/4)

    #To take halos with subsample particles greater between a limit
    sub=Halos['N']
    print(max(sub))

    arg=[]

    for J in range(len(sub)):
        if sub[J]>=L_min and sub[J]<=L_max:
            arg.append(J)
    print(arg)
    del sub

    for k in arg:

        #Finding halos within the proximity range of a particular halo in a looping code
        
        no=[]
        R=Radius #Search radius [Mpc/h] 

        n_mean_v=(N_density*((4/3)*np.pi*R**3))

        n_volume=0
        value=0

        if Halos[k]['x_L2com'][0]<4:

            L_range=0
            H_range=1

        elif Halos[k]['x_L2com'][0]>996:

            L_range=15
            H_range=n

        elif (Halos[k]['x_L2com'][0]%62.5)==0:

            if i==0:
                L_range=0
                H_range=1

            elif i==15:
                L_range=15
                H_range=n   

            else:
                L_range=i-1
                H_range=i+2

        elif (Halos[k]['x_L2com'][0]%62.5)>58.5:

            L_range=i
            H_range=i+2

        elif (Halos[k]['x_L2com'][0]%62.5)<4:
            L_range=i-1
            H_range=i+1

        else:
            L_range=i
            H_range=i+1

        for j in range(L_range,H_range):

            Tree=cKDTree(np.c_[subsamples_A[j][:,0], subsamples_A[j][:,1], subsamples_A[j][:,2]].astype('float16'))

            value=len(Tree.query_ball_point(Halos[k]['x_L2com'],R))

            del Tree

        for N in range(L_range,H_range):
            
            Tree=cKDTree(np.c_[subsamples_B[N][:,0], subsamples_B[N][:,1], subsamples_B[N][:,2]].astype('float16'))

            value+=len(Tree.query_ball_point(Halos[k]['x_L2com'],R))

            n_volume+=(value*10)

            del Tree

        for l in range(L_range,H_range):
            
            Tree=cKDTree(np.c_[field_A[l][:,0], field_A[l][:,1], field_A[l][:,2]].astype('float16'))
            
            value=len(Tree.query_ball_point(Halos[k]['x_L2com'],R))

            del Tree

        for m in range(L_range,H_range):
            
            Tree=cKDTree(np.c_[field_B[m][:,0], field_B[m][:,1], field_B[m][:,2]].astype('float16'))
            
            value+=len(Tree.query_ball_point(Halos[k]['x_L2com'],R))
            
            n_volume+=(value*10)

            del Tree

        Del=(n_volume-n_mean_v)/n_mean_v

        if Del<-0.5:

            x=radial_points(k,Halos,Subsamples[i])

            if np.max(x)<10:
                
                a[0].append(Halos[k]['N'])
                b[0].append(x)
        
                minimum=np.min(x)

                if minimum<c[0]:
                    c[0]=minimum

                d[0].append(Halos[k]['r100_L2com'])

            del x

        if -0.5<=Del<0:

            x=radial_points(k,Halos,Subsamples[i])

            if np.max(x)<10:
                
                a[1].append(Halos[k]['N'])
                b[1].append(x)
        
                minimum=np.min(x)

                if minimum<c[1]:
                    c[1]=minimum

                d[1].append(Halos[k]['r100_L2com'])

            del x

        if 0<=Del<0.5:

            x=radial_points(k,Halos,Subsamples[i])

            if np.max(x)<10:
                
                a[2].append(Halos[k]['N'])
                b[2].append(x)
        
                minimum=np.min(x)

                if minimum<c[2]:
                    c[2]=minimum

                d[2].append(Halos[k]['r100_L2com'])

            del x

        if 0.5<=Del<1:

            x=radial_points(k,Halos,Subsamples[i])

            if np.max(x)<10:
                
                a[3].append(Halos[k]['N'])
                b[3].append(x)
        
                minimum=np.min(x)

                if minimum<c[3]:
                    c[3]=minimum

                d[3].append(Halos[k]['r100_L2com'])

            del x

        if 1<=Del<1.5:

            x=radial_points(k,Halos,Subsamples[i])

            if np.max(x)<10:
                
                a[4].append(Halos[k]['N'])
                b[4].append(x)
        
                minimum=np.min(x)

                if minimum<c[4]:
                    c[4]=minimum

                d[4].append(Halos[k]['r100_L2com'])

            del x

        if Del>=1.5:

            x=radial_points(k,Halos,Subsamples[i])

            if np.max(x)<10:
                
                a[5].append(Halos[k]['N'])
                b[5].append(x)
        
                minimum=np.min(x)

                if minimum<c[5]:
                    c[5]=minimum

                d[5].append(Halos[k]['r100_L2com'])

            del x

    del arg
    return a,b,c,d

def multiprocess2(Halos):

    with multiprocessing.Pool(processes=No_process) as pool:
        result=pool.map(function,Halos) 

    No=[[] for i in range(6)]
    y=[[] for i in range(6)]
    min=[[5] for i in range(6)]
    r100_L2com=[[] for i in range(6)]

    print(result[0][0])
    print(result[0][0][0])

    for i in range(len(Halos)):

        No[0]+=result[i][0][0]
        y[0]+=result[i][1][0]

        if result[i][2][0]<min[0]:
            min[0]=result[i][2][0]
        r100_L2com[0]+=result[i][3][0]

        No[1]+=result[i][0][1]
        y[1]+=result[i][1][1]

        if result[i][2][1]<min[1]:
            min[1]=result[i][2][1]
        r100_L2com[1]+=result[i][3][1]    

        No[2]+=result[i][0][2]
        y[2]+=result[i][1][2]

        if result[i][2][2]<min[2]:
            min[2]=result[i][2][2]
        r100_L2com[2]+=result[i][3][2]   

        No[3]+=result[i][0][3]
        y[3]+=result[i][1][3]
        
        if result[i][2][3]<min[3]:
            min[3]=result[i][2][3]
        r100_L2com[3]+=result[i][3][3]

        No[4]+=result[i][0][4]
        y[4]+=result[i][1][4]
        
        if result[i][2][4]<min[4]:
            min[4]=result[i][2][4]
        r100_L2com[4]+=result[i][3][4]

        No[5]+=result[i][0][5]
        y[5]+=result[i][1][5]
        
        if result[i][2][5]<min[5]:
            min[5]=result[i][2][5]
        r100_L2com[5]+=result[i][3][5] 

    del result

    return No,y,min,r100_L2com

def radial_points(i,halos,subsamples):
    
    halo = halos[i]

    print(halo['N'])

    halo_subsamples_A= subsamples[halo['npstartA'] : halo['npstartA'] + halo['npoutA']] #Finding Subsamples_A
    halo_subsamples_B=subsamples[halo['npstartB'] : halo['npstartB'] + halo['npoutB']]  #Finding Subsamples_B

    halo_subsamples=vstack([halo_subsamples_A,halo_subsamples_B]) # 10% Subsamples of a given Halo
    del halo_subsamples_A,halo_subsamples_B

    #Finding radial points
    
    x=[]
    for i in range(len(halo_subsamples)):

        x1 = np.linalg.norm(halo['x_L2com'] - halo_subsamples['pos'][i])
           
        x.append(x1)

    del halo_subsamples,halo

    return x

header=readdata3('../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_info/halo_info_000.asdf')

#Parameters

#Number density of the box
N_density=(header['ppd']**3/header['BoxSize']**3)

G=4.301*10**(-9)
sigma_8=0.807952
Om0=header['Omega_M']
Ode0=header['Omega_DE']
z=header['Redshift']
H0=header['H0']
h=H0/100
ParticleMassHMsun=header['ParticleMassHMsun']
Ob0=header['omega_b']/h**2
SODensityL1=header['SODensityL1']
n_s=header['n_s']
Boxsize=header['BoxSizeHMpc']

n=16

filename=[]
for i in range(n):
    if i<=9:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_info/halo_info_00'+str(i)+'.asdf'
    else:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_info/halo_info_0'+str(i)+'.asdf'
    filename.append(name)

filename0=[]
for i in range(n):
    if i<=9:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_rv_A/halo_rv_A_00'+str(i)+'.asdf'
    else:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_rv_A/halo_rv_A_0'+str(i)+'.asdf'
    filename0.append(name)

filename1=[]
for i in range(n):
    if i<=9:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_rv_B/halo_rv_B_00'+str(i)+'.asdf'
    else:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/halo_rv_B/halo_rv_B_0'+str(i)+'.asdf'
    filename1.append(name)

filename2=[]
for i in range(n):
    if i<=9:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/field_rv_A/field_rv_A_00'+str(i)+'.asdf'
    else:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/field_rv_A/field_rv_A_0'+str(i)+'.asdf'
    filename2.append(name)

filename3=[]
for i in range(n):
    if i<=9:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/field_rv_B/field_rv_B_00'+str(i)+'.asdf'
    else:
        name='../AbacusSummit/AbacusSummit_highbase_c000_ph100/z3.0/field_rv_B/field_rv_B_0'+str(i)+'.asdf'
    filename3.append(name)

#Finding halo with particles between a limit in a looping code

a=[[] for i in range(6)]
b=[[] for i in range(6)]
c=[[5] for i in range(6)]
d=[[] for i in range(6)]

L_min=6000
L_max=6500

No_process=22

Radius=8

y=[]
No=[]
Halos=[]

halos,Subsamples=multiprocess(filename)
subsamples_A=multiprocess0(filename0)
subsamples_B=multiprocess0(filename1)
field_A=multiprocess0(filename2)
field_B=multiprocess0(filename3)

print(halos[1]['x_L2com'])
print(halos[1][0]['x_L2com'])
print(halos[1][150]['x_L2com'])
#print(halos['x_L2com'][0][0][150])

print('Reading Data Completed')

for i in range(len(halos)):

    value=int(len(halos[i])/4)
    Halos.append(halos[i][0:value])
    Halos.append(halos[i][value:(2*value)])
    Halos.append(halos[i][(2*value):(3*value)])
    Halos.append(halos[i][(3*value):len(halos[i])])

length=[]
[length.append(len(Halos[i])) for i in range(len(Halos))]

a,b,c,d=multiprocess2(Halos)

del halos,Halos,Subsamples,subsamples_A,subsamples_B,field_A,field_B

file_name1='halo_masses_6_3_0'
file_name2='radial_points_6_3_0'
file_name3='min_r_6_3_0'
file_name4='r100_L2com_6_3_0'

with open(file_name1, "wb") as fp:   #Pickling
   pickle.dump(a, fp)

with open(file_name2, "wb") as fp:   #Pickling
   pickle.dump(b, fp)

with open(file_name3, "wb") as fp:   #Pickling
   pickle.dump(c, fp)

with open(file_name4, "wb") as fp:   #Pickling
   pickle.dump(d, fp)

del a,b,c,d

end_time=time.time()

total_time=end_time-start_time

print(f"Total time: {total_time:.2f} seconds")
