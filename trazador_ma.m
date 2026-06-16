function [XE,YE,dK,xd,yd]=trazador_ma(W1,W2,DT,DX,DY,U,V,H,Hx,Hy,NT,L,DIXTTP,DIYTTP,D)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
IMAX = length(H(:,1)); %%IMAX = length(H(:,1))-1;                                                     % TAMAÑO DE LAS MATRICES EN I, número de coordenadas  que seran consideradas en el eje y 
JMAX = length(H(1,:));%%JMAX = length(H(1,:))-1;                                                     % TAMAÑO DE LAS MATRICES EN J, número de coordenadas que serán consideradas en el eje x
cx=0;cy=0;                                                                 % MEDIAS DE LAS GAUSSIANAS CUYO PRODUCTO ES USADO COMO NÚCLEO PARA ESTIMAR LA DENSIDAD p
%% TRAYECTORIAS ESTIMADAS
XE = zeros(NT,L+1);                                                        %CADA FILA DE XE ES LA ESTIMACIÓN DE LAS COORDENADAS X DE LA TRAYECTORIA DE UN CONTAMINANTE ESPECÍFICO
YE = zeros(NT,L+1);                                                        %CADA FILA DE YE ES LA ESTIMACIÓN DE LAS COORDENADAS Y DE LA TRAYECTORIA DE UN CONTAMINANTE ESPECÍFICO
XE(:,1)=DIXTTP;                                                            %x0 ES LA CONDICION INCIAL, I.E., LA COORDENADA X DE LA POSICIÓN INICIAL DE LAS PARTICULAS
YE(:,1)=DIYTTP;                                                            %y0 ES LA CONDICION INCIAL, I.E., LA COORDENADA Y DE LA POSICIÓN INICIAL DE LAS PARTICULAS
for i=1:1:NT
    for j=1:1:L
        TRACER=[XE(i,j), YE(i,j)];
        JCELT = length((DX:DX:TRACER(1)));
        ICELT = length((DY:DY:TRACER(2)));
       
        PARTX = (TRACER(1)-JCELT*DX)/DX;
        PARTY = (TRACER(2)-ICELT*DY)/DY;

        % A CONTINUACIÓN SE COLOCA LA FUNCIÓN QUE INTERPOLACIÓN U, V Y H
        [UPOS,VPOS,HxPOS,HyPOS,HPOS]=interpolaciones(U,V,Hx,Hy,H,ICELT,JCELT,PARTX,PARTY);
       
        XPOS=TRACER(1)+ (UPOS+((HxPOS*D)/HPOS))*DT + sqrt(2*D)*(W1(i,j+1)-W1(i,j));
        YPOS=TRACER(2)+ (VPOS+((HyPOS*D)/HPOS))*DT + sqrt(2*D)*(W2(i,j+1)-W2(i,j)); 
        % A CONTINUACIÓN SE VERIFICA SI UNA PARTICULA ESTA EN AGUA O NO 

        if ((XPOS >= DX) && (XPOS <= DX*JMAX) && (YPOS >= DY) && (YPOS <= DY*IMAX))           
           [XE,YE]=ReboteSimetrico(i,j,H,DX,DY,XPOS,YPOS,TRACER,XE,YE); 
        else
            XE(i,j+1)=TRACER(1);
            YE(i,j+1)=TRACER(2);
        end   
    
    end
end
% A CONTINUACIÓN SE COLOCA LA FUNCIÓN QUE CALCULA LA DENSIDAD POR NUCLEO
[dK,xd,yd]=densidad_nucleo(H,L,XE,YE,NT,cx,cy);
end

