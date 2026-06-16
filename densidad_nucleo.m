function [dK,xd,yd]=densidad_nucleo(H,L,XE,YE,NT,cx,cy);
DX=1/3;
DY=1/3;
b=L+1;
n=length(H(1,:));
m=length(H(:,1));                                                          %número de filas en H y el número de coordenadas el el eje y a  considerar
sigma=1;
h0=NT^(-1/5);
dx=1/4;
xd=DX:dx:DX*n;
yd=DY:dx:DY*m;

f=@(x,y)((1/(sqrt(2*pi)*sigma))^2)*exp(-(1/2)*((x-cx).^2)).*exp(-(1/2)*((y-cy).^2));
normK=dblquad(f,1,m,1,n);

for i=1:1:length(yd)
    for j=1:1:length(xd)
        %if H(i,j)<0
            X=repmat(xd(j),[NT,1]);
            Y=repmat(yd(i),[NT,1]);
            XI=(1/h0)*(X-XE(:,b))-cx;
            YI=(1/h0)*(Y-YE(:,b))-cy;
            K=((1/(sqrt(2*pi)*sigma))^2)*exp(-(1/2)*(XI.^2)).*exp(-(1/2)*(YI.^2));
            dK(i,j)=(1/(normK*(h0^2)*NT))*sum(K); 
        %end
    end
end