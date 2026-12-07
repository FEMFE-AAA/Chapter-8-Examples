
clear
exec ('Newmark_fr.sci',-1);

//Definición de variables
m=1;//kg
k=1;//N/mm

//Vector de tiempos
ti=0;//s
dt=1/100;//s
tf=20;//s
t=[ti:dt:tf];//s

ngdl=3;
M=zeros(ngdl,ngdl);
K=zeros(ngdl,ngdl);
C=zeros(ngdl,ngdl);

M=m*[1 0  0;..
     0 1  0;...
     0 0  2];

K=k*[3 -2  0;...
    -2  3 -1;...
     0 -1  1];

nn=3;
nt=size(t);

[U,V,A]=Newmark_fr(t,K,M,C);
//[U,V,A]=Dif_Centradas(t,K,M,C)

//Postproceso: curvas de evolución temporal de c/grado de libertad
set(gca(),"auto_clear","off")
set(gca(),"grid",[1 1]) 
//Método de Newmark
plot(t,U(1,:),'-.k')
e = gce();
e.children.line_style = 1;
e.children.thickness = 2;
plot(t,U(2,:),'-k')
e = gce();
e.children.line_style = 2;
e.children.thickness = 2;
plot(t,U(3,:),':k')
e = gce();
e.children.line_style = 8;
e.children.thickness = 3;
legend('Masa 1','Masa 2','Masa 3');
xlabel('Tiempo [s]]');
ylabel('Desplazamiento adimensional');
title('Respuesta Dinámica - Método de Newmark')








