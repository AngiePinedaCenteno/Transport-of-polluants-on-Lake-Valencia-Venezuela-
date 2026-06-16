function [XE,YE]=ReboteSimetrico(i,j,H,DX,DY,XPOS,YPOS,TRACER,XE,YE)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Esta funciòn calcula el rebote simètrico de un punto que no està en la 
% superficie del lago en estudio.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         JCELP = length((DX:DX:XPOS));                                     %% j es el ìndice correspondiente al punto (XPOS, YPOS) sobre la malla de la batimetrìa del lago                                  
         ICELP = length((DY:DY:YPOS));                                     %% i  es el ìndice correspondiente al punto (XPOS, YPOS) sobre la malla de la batimetrìa del lago 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if (H(ICELP,JCELP)<=1)                                                     %% condiciòn verificada por los puntos en la superficie del lago
    XE(i,j+1)=XPOS;
    YE(i,j+1)=YPOS;
else
    %% calculation  of  the symmetrical rebound 
    dpb=zeros(1,4);                                                        %% sus entradas alojaran las distancias  horizontales y verticales desdec(XPOS,YPOS) al borde mas cerca del lago
    l=zeros(1,4);                                                          
    C1=find(H(ICELP,1:JCELP)<=1);                                           %% contiene los indices de celda con agua a la izquierda                                   
    l(1)=length(C1);                                                       
    H1=H;
    H1(ICELP,1:JCELP)=4.5*ones(1,JCELP);
    C2=find(H1(ICELP,:)<=1);                                               %% contiene los ìndices de celdas con agua a la derecha                                             
    l(2)=length(C2);                                                       
    F1=find(H(1:ICELP,JCELP)<=1);                                          %% contiene los ìndices de celdas con agua por debajo                                         
    l(3)=length(F1);                                                       
    H2=H;
    H2(1:ICELP,JCELP)=4.5*ones(ICELP,1);
    F2=find(H2(:,JCELP)<=1);                                               %% contiene los ìndices de celdas con agua por arriba                                             
    l(4)=length(F2);                                                       
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if (l(1)>=1)
        dpb(1)=abs(XPOS-(C1(end)+1)*DX);                                   %% dpb(1) es la distancia horizontal del punto (XPOS, YPOS)  al borde del lago a la izquierda                             
    else
        dpb(1)=100;                                                        
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if (l(2)>=1)
        dpb(2)=abs((C2(1)*DX)-XPOS);                                       %% dpb(2) es la distancia horizontal del punto (XPOS, YPOS)  al borde del lago a la derecha
    else
        dpb(2)=100;                                                        
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if (l(3)>=1)
        dpb(3)=abs(YPOS-(F1(end)+1)*DY);                                    
    else
        dpb(3)=100;
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if (l(4)>=1)
        dpb(4)=abs((F2(1)*DY)-YPOS);                                        
    else
        dpb(4)=100;
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    mdpb=min(dpb) ;                                                        %% minima de las distancias verticales y horizontales desde (XPOS,YPOS) al borde del lago 
    if (mdpb<=2/3)                                                         %% mdpb es el mìnimo para las distancias verticales y horizontales                                                                                          
        Dis=find(dpb == mdpb);                                             %%contiene los i`ndices que identifican la direcciòn de la mìnima distancia                                                                                  
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        lD=length(Dis);
        XPOSp=zeros(1,lD);                                                                                                                                                                                  
        YPOSp=zeros(1,lD);                                                 
        ICELPp=zeros(1,lD);                                                                          
        JCELPp=zeros(1,lD);                                                                                                
        Hp=zeros(1,lD);                                                    
        %% Computes  of the possible position (XE(i,j+1),Y(i,j+1)) of the 
        %  i-th particle into the lake
        for h=1:lD
            if (Dis(h)== 1)
               if (dpb(1)== 0)
               XPOSp(h)=((C1(end)+1)*DX)-0.001;                                    
               YPOSp(h)=YPOS;                                                                                            
               ICELPp(h)= ICELP;                                           
               JCELPp(h)= length(DX:DX:XPOSp(h));                        
               Hp(h)=H(ICELPp(h),JCELPp(h));                                                 
               else
               XPOSp(h)=((C1(end)+1)*DX)-dpb(1);                                   
               YPOSp(h)=YPOS;                                                                                            
               ICELPp(h)= ICELP;                                           
               JCELPp(h)= length((DX:DX:XPOSp(h)));                        
               Hp(h)=H(ICELPp(h),JCELPp(h));                               
               end
            elseif (Dis(h)== 2)
                if (dpb(2)== 0)
                XPOSp(h)= (C2(1)*DX)+0.001;
                YPOSp(h)= YPOS;
                ICELPp(h)= ICELP;
                JCELPp(h)= length((DX:DX:XPOSp(h)));
                Hp(h)=H(ICELPp(h),JCELPp(h));                    
                else
                XPOSp(h)= (C2(1)*DX)+dpb(2);
                YPOSp(h)= YPOS;
                ICELPp(h)= ICELP;
                JCELPp(h)= length((DX:DX:XPOSp(h)));
                Hp(h)=H(ICELPp(h),JCELPp(h));
                end
            elseif (Dis(h)== 3)
                if (dpb(3)== 0)
                XPOSp(h)=XPOS;
                YPOSp(h)=((F1(end)+1)*DY)-0.001; 
                ICELPp(h)=length((DY:DY:YPOSp(h)));  
                JCELPp(h)=JCELP;
                Hp(h)=H(ICELPp(h),JCELPp(h));                    
                else
                XPOSp(h)=XPOS;
                YPOSp(h)=((F1(end)+1)*DY)-dpb(3); 
                ICELPp(h)=length((DY:DY:YPOSp(h)));  
                JCELPp(h)=JCELP;
                Hp(h)=H(ICELPp(h),JCELPp(h));
                end
            else
                if (dpb(4)== 0)
                XPOSp(h)=XPOS;
                YPOSp(h)=(F2(1)*DY)+0.001;
                ICELPp(h)=length((DY:DY:YPOSp(h)));
                JCELPp(h)=JCELP;
                Hp(h)=H(ICELPp(h),JCELPp(h));                    
                else
                XPOSp(h)=XPOS;
                YPOSp(h)=(F2(1)*DY)+dpb(4);
                ICELPp(h)=length((DY:DY:YPOSp(h)));
                JCELPp(h)=JCELP;
                Hp(h)=H(ICELPp(h),JCELPp(h));
                end
            end
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        CELF=find(Hp <= 1);                                                %% esta instrucciòn chequea si luego de efectuar el rebote simètrico el punto cae en el agua
        lCELF=length(CELF);                                                
        if (lCELF >= 1)
            IndexFi=CELF(1); 
            XE(i,j+1)= XPOSp(IndexFi);
            YE(i,j+1)= YPOSp(IndexFi);
        else
          XE(i,j+1)= TRACER(1);                                                                                                                   
          YE(i,j+1)= TRACER(2);                                                                                        
        end
    else
        XE(i,j+1)= TRACER(1);                                                                                          
        YE(i,j+1)= TRACER(2);                                                 
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end
end
