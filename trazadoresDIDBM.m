function [XE,YE,dK,xd,yd,XE1,YE1,dK1,NT,UT,VT,H,Hx,Hy,domx,domy,L,TL,D,casDI]=trazadoresDIDBM
L=500;
TL=20;
D=0.04;
casDI=1; 
DT = 3*0.1191;%%DT = 0.01; 
load('Datacn1.mat')
[H,Hx,Hy,domx,domy]=batimetria_valencia_Saa(Datacn1);
load('um.mat')
load('vm.mat')
U=um;V=vm;
DX=1/3; DY=1/3;                                                            % PASO EN LA DIRECCIÓN X E Y, RESPECTIVAMENTE, ambos son 1/3 en metros
%%DT = 0.01; %%DT = 3*0.1191;     
%% A CONTINUACIÓN SE COLOCA LA FUNCIÓN QUE CALCULA LOS BROWNIANOS
DistribucionInicial=casDI;
switch DistribucionInicial
    case 1 
    load('PuntosDistribucionInicialEjemplo1.mat')
    NT = length(DIXTTP);                                                   % NUMERO DE TRAYECTORIAS
    [W1,W2]=MBT(L,NT,DT);
    RAN=randn(NT,2);
    [XE,YE,dK,xd,yd]=trazador_ma(W1,W2,DT,DX,DY,U,V,H,Hx,Hy,NT,L,DIXTTP,DIYTTP,D);
    [XE1,YE1,dK1,xd,yd,UT,VT]=trazador_ma_va(W1,W2,DT,DX,DY,U,V,H,Hx,Hy,NT,L,TL,RAN,DIXTTP,DIYTTP,D); 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    case 2 
    load('PuntosDistribucionInicialEjemplo2.mat')
    NT = length(DIXTTP);                                                   % NUMERO DE TRAYECTORIAS
    [W1,W2]=MBT(L,NT,DT);
    RAN=randn(NT,2);
    [XE,YE,dK,xd,yd]=trazador_ma(W1,W2,DT,DX,DY,U,V,H,Hx,Hy,NT,L,DIXTTP,DIYTTP,D);
    [XE1,YE1,dK1,xd,yd,UT,VT]=trazador_ma_va(W1,W2,DT,DX,DY,U,V,H,Hx,Hy,NT,L,TL,RAN,DIXTTP,DIYTTP,D);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end
end


