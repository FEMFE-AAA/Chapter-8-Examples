function[U,V,A]=Newmark_fr(t,K,M,C)
//
////////////////////////////////////////////////////////////////////////////////
//Método de Integración Directa en el Tiempo de Newmark
//Implementación basada en el apunte: 'Métodos de Integración Temporal Directa'
//Variables de Entrada: Tiempos inicial, final y tamaño del incremento de tiempo,
//t0, tf, dt, matrices de masa (M), de rigidez (K) y de amortiguamiento (C)
//Variables de Salida: Vectores de tiempos, de desplazamientos, de velocidades y
//de aceleraciones: t, U, V y A.
////////////////////////////////////////////////////////////////////////////////
// CGF-12-2020
////////////////////////////////////////////////////////////////////////////////

//Dimensionamiento e iniciación de vectores y matrices
nt1=size(t);
nt=nt1(1,2);
ngdl1=size(K(:,1));
ngdl=ngdl1(1,1);
//
U=zeros(ngdl,nt);
V=zeros(ngdl,nt);
A=zeros(ngdl,nt);
Keff=zeros(ngdl,ngdl);
F=ones(ngdl,1);
Feff=ones(ngdl,1);

//Parámetros de Newmark
beta_N=1/4;
gamma_N=1/2;

a0=1/beta_N/dt^2;
a1=gamma_N/beta_N/dt;
a2=1/beta_N/dt;
a3=1/(2*beta_N)-1;
a4=gamma_N/beta_N-1;
a5=dt/2*(gamma_N/beta_N-2);
a6=dt*(1-gamma_N);
a7=gamma_N*dt;

//Condiciones Iniciales
U(1,1)=0;
U(2,1)=0;
U(3,1)=-1;

Fo=1;
wf=1;

//Matriz de rigidez efectiva (es constante, no es función de t) - Inversa
Keff=K+a0*M+a1*C;
inv_Keff=Keff^-1;
//Lazo a lo largo del tiempo
for ti=2:nt
    F=zeros(ngdl,1);
    //F(3)=Fo*sin(wf*t(ti));
    Feff=F+M*(a0*U(:,ti-1)+a2*V(:,ti-1)+a3*A(:,ti-1))+...
             C*(a1*U(:,ti-1)+a4*V(:,ti-1)+a5*A(:,ti-1));
    //Cálculo del vector de desplazamientos
    U(:,ti)=(Feff'*inv_Keff)';
    //Actualización de los vectores de aceleración y velocidad
    A(:,ti)=a0*(U(:,ti)-U(:,ti-1))-a2*V(:,ti-1)-a3*A(:,ti-1);
    V(:,ti)=V(:,ti-1)+a6*A(:,ti-1)+a7*A(:,ti);
end

endfunction
