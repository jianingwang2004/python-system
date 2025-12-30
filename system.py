# -*- coding: utf-8 -*-
"""
Created on Mon Jul  3 15:47:28 2023

@author: Lenovo
"""

import sys,math
import numpy as np
import random as rd
import matplotlib.pyplot as plt

def mooring_choose(i): #锚链选型
    x=np.array([[0.078,3.2],[0.105,7],[0.12,12.5],[0.15,19.5],[0.18,28.12]])
    L=x[i-1,0];dm=x[i-1,1]
    h=[]
    h.append(L)
    h.append(dm)
    return h

def F_wind(S,v): #风力计算
    F=0.625*S*(v**2)
    return F

def F_float(V): #浮力计算
    rho_sea=1025;g=9.8
    F=rho_sea*V*g;
    return F

def function_F1(h,v_wind): #浮标受力计算，h为吃水深度
    D=2;H=2;m=1000;g=9.8 #浮标参数
    V=math.pi*h*((D/2)**2) #排水体积
    S_w=D*(H-h) #迎风面
    F_f=F_float(V) #浮力
    F_w=F_wind(S_w,v_wind) #风力
    theta1=math.atan((F_w)/(F_f-m*g)) #初始角度
    T1=(F_w)/math.sin(theta1) #初始拉力
    h=[]
    h.append(theta1)
    h.append(T1)
    return h

def function_F2(T1,theta1,m,V): #钢管、钢桶和锚链的受力方程求解
    g=9.8
    F_f=F_float(V) #浮力
    theta2=math.atan((T1*math.sin(theta1))/(F_f+T1*math.cos(theta1)-m*g)) #力的角度
    T2=(T1*math.sin(theta1))/math.sin(theta2) #力
    phi1=math.atan((T1*math.sin(theta1))/(T1*math.cos(theta1)+F_f/2-m*g/2)) #钢管、钢桶和锚链的倾角
    h=[]
    h.append(T2)
    h.append(theta2)
    h.append(phi1)
    return h

def mooring_system(H,h,v_wind,M): #系泊系统主函数
    L_all=22.05;rho_Fe=7800 #锚链总长和密度
    [dL,dm]=mooring_choose(2) #锚链选型
    N=int(L_all/dL)+5 #锚链节数
    m=np.ones((1,N))
    m[0][0]=10;m[0][1]=10;m[0][2]=10;m[0][3]=10;m[0][4]=100;m[0][5]=dL*dm+M
    for i in range(6,N):
        m[0][i]=dL*dm
    L=np.ones((1,N))
    for i in range(5,N):
        L[0][i]=dL
    V=np.ones((1,N))
    V[0][0]=(0.05/2)**2*math.pi;V[0][1]=(0.05/2)**2*math.pi;V[0][2]=(0.05/2)**2*math.pi;V[0][3]=(0.05/2)**2*math.pi;V[0][4]=(0.3/2)**2*math.pi
    for i in range(5,N):
        V[0][i]=m[0][i]/rho_Fe
    T=np.zeros((1,N+1));theta=np.zeros((1,N+1));phi=np.zeros((1,N)) #每节锚链的受力及其角度
    k=function_F1(h, v_wind)#浮标的受力计算
    theta[0][0]=k[0]
    T[0][0]=k[1]
    r=[0,0,0,0,0]; deep=0  
    for i in range(0,N):
        t=function_F2(T[0][i],theta[0][i],m[0][i],V[0][i]) 
        T[0][i+1]=t[0]
        theta[0][i+1]=t[1]
        phi[0][i]=t[2]
        deep=deep+L[0][i]*math.cos(phi[0][i])
        if phi[0][4]>math.radians(5):
            return r
        if phi[0][i]<math.radians(0):
            return r
        if phi[0][i]>math.radians(90): 
            break
        if deep>(H-h):
            break
    if i==N-1:
        if phi[0][i]<=math.radians(74):
            return r
    else:
        for j in range(i,N):
            phi[0][j]=math.radians(90)
    deep=0;r=0;x1=0;y1=0;x=[];y=[]
    for i in range(0,N):
        deep=deep+L[0][i]*math.cos(phi[0][i]) #计算深度
        r=r+L[0][i]*math.sin(phi[0][i]) #计算游走半径
        if i<=N:
            x1=x1+L[0][N-i-1]*math.sin(phi[0][N-i-1])
            y1=y1+L[0][N-i-1]*math.cos(phi[0][N-i-1])
            x.append(x1);y.append(y1) #计算各节点坐标
    q=[]
    q.append(deep)
    q.append(r)
    q.append(x)
    q.append(y)
    q.append(phi)
    return q

def mooring_ca(H,v_wind,M): #吃水深度确定
    N=1000;e=[];mine=[]
    for i in range(0,N):
        h0=2*rd.random()
        q=mooring_system(H,h0,v_wind,M)
        e.append(abs(q[0]-H))
        mine.append(min(e))
        if i==0:
            h=h0
        else:
            if mine[i]<mine[i-1]:
                h=h0            
    return h

def mooring_plot(deep,phi,r,x,y,v_wind,h0):
    plt.figure()
    plt.plot(x,y,'r') # 绘制系泊系统
    plt.plot(np.linspace(0,x[-1]+5,100),18*np.ones(100),'b:') # 画出水面   
    plt.axis([0,x[-1]+5,0,y[-1]+5]) # 设置坐标轴范围
    plt.title('v_wind= {} m/s'.format(v_wind)) # 标题
    
    y = np.array(y)
    f = np.where(y > 0)[0]
    x0 = x[f[0]]
    if(phi[0][2]==90 and x0 > 1): # 拖地计算拖地长度
        plt.text(x0, 1, 'x0')
        plt.text(x0/2, 2, '{}m'.format(str(x0)))
    else: # 不拖地计算锚链与海底的夹角
        fai_end = (math.pi/2 - phi[0][-1])*180/math.pi
        f1 = np.where(y > 1)[0]
        x0 = x[f1[0]]
        plt.text(x0, 0.5, '{}°'.format(str(fai_end)))
        
    #画出吊着球的绳
    fai_bucket = phi[0][-5]
    x0 = x[-6]
    y0 = y[-6]
    y0 = np.linspace(y0, y0-2, 100)
    x0 = x0 * np.ones_like(y0)
    plt.plot(x0, y0, 'r')    
    
    # 画出球
    t = np.arange(0, 2*math.pi, 0.01)
    x2 = x0[-1] + 0.5 * np.sin(t)
    y2 = y0[-1] + 0.5 * np.cos(t)
    plt.fill(x2, y2, 'r')

    plt.text(x[-31], y0[-1]-2, '{}°'.format(str(fai_bucket)))
    plt.text(x[-1]/2, y[-1]+2, 'r= {} m'.format(str(r)))
    plt.text(x[-1]+3, y[-1]-2, 'h= {} m'.format(str(h0)))
    
    #画出浮标
    x1 = [x[-1]-1, x[-1]-1, x[-1]+1, x[-1]+1]
    y1 = [y[-1], y[-1]+2, y[-1]+2, y[-1]]
    plt.fill(x1, y1, 'r')
    
    #画出锚
    x3 = [-0.5, -0.5, 0.5, 0.5]
    y3 = [-0.5, 0.5, 0.5, -0.5]
    plt.fill(x3, y3, 'r')

    plt.axis('equal')
    plt.show()

v_wind = [12, 24]
M = 1200
H = 18

for i in range(2):
    for j in range(1000000):
        h = mooring_ca(H, v_wind[i], M)  # 计算吃水深度
        deep, r, x, y, phi = mooring_system(H,h,v_wind[i], M)  # 计算水深，游走半径，节点坐标，钢桶倾角
        if deep!=0:
            break
    print(deep)
    mooring_plot(deep, phi, r, x, y, v_wind[i], h)