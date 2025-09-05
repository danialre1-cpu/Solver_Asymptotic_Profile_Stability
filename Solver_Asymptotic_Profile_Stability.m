clc;
clear;
close all;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % Write your code in this section

% tol=0.001
%  
% for Ree=54390:5000:75000
%     for alpha=0.01:0.005:0.25;
%  
% [c,~]=ssolver('Ree',Ree,'alpha',alpha);
% 
% if imag(c)>0 && imag(c) <= tol
%     figure(1)
%     scatter(Ree,alpha)
%     xlim([45000,74088])
%     ylim([0.05,0.2])
%     hold on
% end
% 
%     end
% end



[c,c2]=ssolver('Ree',53390,'alpha',0.155);
figure(1)
scatter(real(c2),imag(c2))
xlabel('Cr')
ylabel('Ci')





%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%








    
function [yy,yy1]=ssolver(args)
arguments
args.alpha= 0.1555;
args.Ree=54370;
args.NN=190;
args.yif=50;
    
    
    
end
NN=args.NN;

tol=0.1;
AA=[NN,NN+1];
for N=AA
alpha=args.alpha;
Ree=args.Ree;
yif=args.yif;

coeff=2/(yif);



eta=flip(cos(((1:N)-1)/(N-1)*pi));
Eta1=eta;

y_equal=(eta*yif+yif)/2;

V111=1-exp(-y_equal);
V222=exp(-y_equal)*coeff^-1;
V333=-exp(-y_equal)*coeff^-2;


A=zeros(N+2,N+2);
B=zeros(N+2,N+2);

zeta=-1;
 for k=1:N+2    
     m=k-1;
     zeta=-1;
     A(1,k)=cos(m*acos(zeta));
     A(N,k)=(coeff)*(-m^2*cos(pi*m));
     zeta=1;
     A(N+1,k)=(cos(m*acos(zeta)));
     A(N+2,k)=(coeff)*m^2;   
 end




k=0;
for j=2:N-1
    V1=V111(j);
    V2=V222(j);
    V3=V333(j);
    eta=Eta1(j);
    k=0;
    for M=0:N+1
        k=k+1;
A(j,k) = (0.15e2 * coeff ^ 4 * M * ((-eta ^ 2 + 1) ^ (-0.7e1 / 0.2e1)) * sin(M * acos(eta)) * (eta ^ 3)) - (0.15e2 * coeff ^ 4 * M ^ 2 / ((-eta ^ 2 + 1) ^ 3) * cos(M * acos(eta)) * (eta ^ 2)) + (0.9e1 * coeff ^ 4 * M * ((-eta ^ 2 + 1) ^ (-0.5e1 / 0.2e1)) * sin(M * acos(eta)) * eta) - (0.6e1 * coeff ^ 4 * M ^ 3 * ((-eta ^ 2 + 1) ^ (-0.5e1 / 0.2e1)) * sin(M * acos(eta)) * eta) - (0.4e1 * coeff ^ 4 * M ^ 2 / ((-eta ^ 2 + 1) ^ 2) * cos(M * acos(eta))) + (coeff ^ 4 * M ^ 4 / ((-eta ^ 2 + 1) ^ 2) * cos(M * acos(eta))) + (alpha ^ 4 * cos(M * acos(eta))) - (0.2e1 * alpha ^ 2 * coeff ^ 2 * M * ((-eta ^ 2 + 1) ^ (-0.3e1 / 0.2e1)) * sin(M * acos(eta)) * eta) + (0.2e1 * alpha ^ 2 * coeff ^ 2 * M ^ 2 / (-eta ^ 2 + 1) * cos(M * acos(eta))) + (0.3e1 * coeff ^ 3 * M * ((-eta ^ 2 + 1) ^ (-0.5e1 / 0.2e1)) * sin(M * acos(eta)) * (eta ^ 2)) - (0.3e1 * coeff ^ 3 * M ^ 2 / ((-eta ^ 2 + 1) ^ 2) * cos(M * acos(eta)) * eta) + (coeff ^ 3 * M * ((-eta ^ 2 + 1) ^ (-0.3e1 / 0.2e1)) * sin(M * acos(eta))) - (coeff ^ 3 * M ^ 3 * ((-eta ^ 2 + 1) ^ (-0.3e1 / 0.2e1)) * sin(M * acos(eta))) - (alpha ^ 2 * coeff * M * ((-eta ^ 2 + 1) ^ (-0.1e1 / 0.2e1)) * sin(M * acos(eta))) + 1i * (alpha ^ 3) * Ree * V1 * cos(M * acos(eta)) + -1i * alpha * Ree * V1 * (coeff ^ 2) * M * ((-eta ^ 2 + 1) ^ (-0.3e1 / 0.2e1)) * sin(M * acos(eta)) * eta + 1i * alpha * Ree * (coeff ^ 2) * V3 * cos(M * acos(eta)) + 1i * alpha * Ree * V1 * (coeff ^ 2) * (M ^ 2) / (-eta ^ 2 + 1) * cos(M * acos(eta));
B(j,k) = 1i * alpha * Ree * coeff ^ 2 * M * ((-eta ^ 2 + 1) ^ (-0.3e1 / 0.2e1)) * sin(M * acos(eta)) * eta + -1i * alpha * Ree * coeff ^ 2 * (M ^ 2) / (-eta ^ 2 + 1) * cos(M * acos(eta)) + -1i * alpha ^ 3 * Ree * cos(M * acos(eta));
    end
    
end


if N==AA(1);
C1=eig(A,-B);
elseif N==AA(2);
C2=eig(A,-B);
end    
end

CC=[];

for i=1:numel(C1)
   
    for j=1:numel(C2)
       
                
               if abs(imag(C1(i)-C2(j)))<tol &&  abs(real(C1(i)-C2(j)))<tol

            CC(end+1)=C1(i);
            break;
        end
    end
end

   for ii=1:numel(CC)
       if imag(CC(ii))==max(imag(CC))
           break;
       end
   end
yy1=CC;
 %scatter(real(CC),imag(CC))
yy= CC(ii);
imag(CC(ii));
 real(CC(ii))*alpha;
 
 [V,C]=eig(A,-B);
 CS=size(C);
%  for i=1:CS(1)
%      for j=1:CS(2)
%        if imag(C(i,j))>0 && imag(C(i,j))<10^-4;
%            'yes'
%            iii=i;
%            jjj=j;
%            C(i,j)
%            break;
%        end
%          
%          
%      end
%  end

 for i=1:CS(1)
     for j=1:CS(2)
       if abs(C(i,j)-yy)<10^-6;
           'yes'
           iii=i;
           jjj=j;
           C(i,j)
           break;
       end
         
         
     end
 end

VV=V(:,jjj);
figure(2)
scatter(real(VV),imag(VV))
xlabel('real')
ylabel('imag')
 %C(1,10)
 norm(VV)
 
end