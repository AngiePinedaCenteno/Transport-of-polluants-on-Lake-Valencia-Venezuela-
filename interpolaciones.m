function [UPOS,VPOS,HxPOS,HyPOS,HPOS]=interpolaciones(U,V,Hx,Hy,H,ICELT,JCELT,PARTX,PARTY);   %interpolaciones(U,V,Hx,Hy,H,ICELT,JCELT,IMAX,JMAX,PARTX,PARTY);

        if (H(ICELT,JCELT)~=4.5)
            U01 = (1-PARTX)*U(ICELT,JCELT)+PARTX*U(ICELT, JCELT+1);
            U32 = (1-PARTX)*U(ICELT+1,JCELT)+PARTX*U(ICELT+1,JCELT+1);
            UPOS = (1-PARTY)*U01+PARTY*U32;
            
            V01 = (1-PARTX)*V(ICELT,JCELT)+PARTX*V(ICELT, JCELT+1);
            V32 = (1-PARTX)*V(ICELT+1,JCELT)+PARTX*V(ICELT+1,JCELT+1);
            VPOS = (1-PARTY)*V01+PARTY*V32;
            
            H01 = (1-PARTX)*H(ICELT,JCELT)+PARTX*H(ICELT, JCELT+1);
            H32 = (1-PARTX)*H(ICELT+1,JCELT)+PARTX*H(ICELT+1,JCELT+1);
            HPOS = (1-PARTY)*H01+PARTY*H32;
            
            Hx01 = (1-PARTX)*Hx(ICELT,JCELT)+PARTX*Hx(ICELT, JCELT+1);
            Hx32 = (1-PARTX)*Hx(ICELT+1,JCELT)+PARTX*Hx(ICELT+1,JCELT+1);
            HxPOS = (1-PARTY)*Hx01+PARTY*Hx32;
            
            Hy01 = (1-PARTX)*Hy(ICELT,JCELT)+PARTX*Hy(ICELT, JCELT+1);
            Hy32 = (1-PARTX)*Hy(ICELT+1,JCELT)+PARTX*Hy(ICELT+1,JCELT+1);
            HyPOS = (1-PARTY)*Hy01+PARTY*Hy32;
        else
               UPOS = 0;                                                   
               VPOS = 0;                                                   
               HPOS = 0;                                                   
               HxPOS = 0;                                                  
               HyPOS = 0;                                                  
        end
end
