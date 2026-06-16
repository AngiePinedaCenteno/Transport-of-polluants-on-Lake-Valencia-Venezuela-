function [Ut,Vt]=vuelo(i,j,DT,TL,W1,W2,RAN);
gm=1;                                                                      %gm=1/TL;gm es gamma de acuerdo con la notación del heemink
UV0=(sqrt(TL/2)*gm)*RAN(i,:);                                              %UV0(i)=sqrt(TL/2)*randn(1,2)
if (j==1)
   Ut=UV0(1);
   Vt=UV0(2);
else
    m=(j-1)*DT;
    K1=-1/TL;
    h1=zeros(1,j-1);
    h2=zeros(1,j-1);
for k=1:1:j-1
    h1(k)=exp(K1*(m-((k-1)*DT)))*(W1(i,k+1)-W1(i,k));
    h2(k)=exp(K1*(m-((k-1)*DT)))*(W2(i,k+1)-W2(i,k));
end
Ut=UV0(1)*exp(K1*m)+sum(h1);
Vt=UV0(2)*exp(K1*m)+sum(h2);
end