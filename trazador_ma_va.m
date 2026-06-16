function [XE,YE,dK,xd,yd,UT,VT]=trazador_ma_va(W1,W2,DT,DX,DY,U,V,H,Hx,Hy,NT,L,TL,RAN,DIXTTP,DIYTTP,D)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%                                                   
IMAX = length(H(:,1));%%IMAX = length(H(:,1))-1;                                                     % TAMAÑO DE LAS MATRICES EN I, número de coordenadas  que seran consideradas en el eje y 
JMAX = length(H(1,:));%%JMAX = length(H(1,:))-1;                                                     % TAMAÑO DE LAS MATRICES EN J, número de coordenadas que serán consideradas en el eje x
cx=0;cy=0;                                                                 % MEDIAS DE LAS GAUSSIANAS CUYO PRODUCTO ES USADO COMO NÚCLEO PARA ESTIMAR LA DENSIDAD p
XE = zeros(NT,L+1);                                                        %CADA FILA DE XE ES LA ESTIMACIÓN DE LAS COORDENADAS X DE LA TRAYECTORIA DE UN CONTAMINANTE ESPECÍFICO
YE = zeros(NT,L+1);                                                        %CADA FILA DE YE ES LA ESTIMACIÓN DE LAS COORDENADAS Y DE LA TRAYECTORIA DE UN CONTAMINANTE ESPECÍFICO
XE(:,1)=DIXTTP;                                                            %x0 ES LA CONDICION INCIAL, I.E., LA COORDENADA X DE LA POSICIÓN INICIAL DE LAS PARTICULAS
YE(:,1)=DIYTTP;                                                            %y0 ES LA CONDICION INCIAL, I.E., LA COORDENADA Y DE LA POSICIÓN INICIAL DE LAS PARTICULAS
UT = zeros(NT,L+1);                                                        %CADA FILA DE XE ES LA ESTIMACIÓN DE LAS COORDENADAS X DE LA TRAYECTORIA DE UN CONTAMINANTE ESPECÍFICO
VT = zeros(NT,L+1);
%D=0.01;%%D=0.0013;%%D=0.04;%%D=0.01;%%D=0.0013;%%D=0.01/2;%D=0.04;%D = 0.00005; %D = 0.00005;                                                               %D = 0.25;%*ones(length(H(:,1)),length(H(1,:)));                              %matriz de coeficientes  de difusión  por nodo temporal                             
sigma = sqrt(2*D)/TL;
                                                                     %%psb cuenta el número de veces que las particulas se salen del borde pero no de la malla
%%%% LA FUNCIÓN fix() TOMA EL ENTERO DE UN NUMERO
for i=1:1:NT
    for j=1:1:L
        TRACER=[XE(i,j), YE(i,j)];
        JCELT = length((DX:DX:TRACER(1)));
        ICELT = length((DY:DY:TRACER(2)));
       
        PARTX = (TRACER(1)-JCELT*DX)/DX;
        PARTY = (TRACER(2)-ICELT*DY)/DY;
        
        % A CONTINUACIÓN SE CALCULA LA INTERPOLACIÓN DE U, V Y H
        [UPOS,VPOS,HxPOS,HyPOS,HPOS]= interpolaciones(U,V,Hx,Hy,H,ICELT,JCELT,PARTX,PARTY);             %interpolaciones(U,V,Hx,Hy,H,ICELT,JCELT,IMAX,JMAX,PARTX,PARTY);
      
        % A CONTINUACIÓN SE CALCULAN LAS VELOCIDADES ALEATORIAS Ut Y Vt
        [Ut,Vt]=vuelo(i,j,DT,TL,W1,W2,RAN);
        UT(i,j)=Ut;
        VT(i,j)=Vt;
        XPOS=TRACER(1)+ (UPOS+sigma*Ut+((HxPOS*D)/HPOS))*DT  ;             %+ sqrt(2*D)*(W1(i,j+1)-W1(i,j));
        YPOS=TRACER(2)+ (VPOS+sigma*Vt+((HyPOS*D)/HPOS))*DT  ;             %+ sqrt(2*D)*(W2(i,j+1)-W2(i,j)); 
        if ((XPOS >= DX) && (XPOS <= DX*JMAX) && (YPOS >= DY) && (YPOS <= DY*IMAX))            % ((XPOS >= DX) && (XPOS <= DX*JMAX) && (YPOS >= DY) && (YPOS <= DY*IMAX))
            [XE,YE]=ReboteSimetrico(i,j,H,DX,DY,XPOS,YPOS,TRACER,XE,YE);
        else
                                                        
            XE(i,j+1)=TRACER(1);
            YE(i,j+1)=TRACER(2);
        end

    end
end

% A CONTINUACIÓN SE COLOCA LA FUNCIÓN QUE CALCULA LA DENSIDAD POR NUCLEO
[dK,xd,yd]=densidad_nucleo(H,L,XE,YE,NT,cx,cy);


% A CONTINUACIÓN SE COLOCA LAS GRAFICAS PARA CADA CALCULO

% figure(3)
% hold on
% quiver(domx,domy,U,V);
% %title('NT=2;T=50; L=9000; x0=24.1; y0=17')
% plot(XE(1,1),YE(1,1),'rs','MarkerEdgeColor','k','MarkerFaceColor','r')
% for i=1:1:NT
%     plot(XE(i,:),YE(i,:),'k');
%     plot(XE(i,L+1),YE(i,L+1),'rs','MarkerEdgeColor','k','MarkerFaceColor','g')
% end
% figure(4)
% hold on
% plot(XE(:,L+1),YE(:,L+1),'rs','MarkerEdgeColor','k','MarkerFaceColor','g')
% %title('Densidad por Nucleo Gaussiano con: NT=2;T=50; L=9000; x0=24.1; y0=17')
% plot(XE(1,1),YE(1,1),'rs','MarkerEdgeColor','k','MarkerFaceColor','r')
% contour(domx,domy,H,[0 0],'black');
% surf(xd,yd,dK);view(0,90);
end