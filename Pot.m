function [ V,gV ] =Pot(position,casV)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function computes the potential of the inpum variable named position
%
% The input variables of this function are "position" and "casV". The input
% variable named "position" represents the value, vector or matrix on which
% will be evaluated the potential of the system, and the input variable de-
% noted by casV determines the specific potential that will be used. There 
% are  five possibles potentials in this script, for this reason , the po-
% ssibles values for the input variable casV are 1,2,3,4 and 5. When you 
% replace the input variable "casV"  by the number i in {1,2,3,4,5}, you 
% choose the potential corresponding to the case i .
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Potential_Hypoelyptic_Diffusion=casV;
switch Potential_Hypoelyptic_Diffusion
    case 1 
        %% Potential 1 (Trigonometric) 
        V=-cos(position);                                                  %% values of the potential on position
        gV=sin(position);                                                  %% values of the gradient of the potential
    case 2 
        %% Potential 2 (Trigonometric) 
        V=2-cos(position);                                                 %% values of the potential on position
        gV=sin(position);                                                  %% values of the gradient of the potential
    case 3 
        %% Potential 3 (Polynomial )
         V=position.^2;                                                    %% values of the potential on position
         gV=2*position;                                                    %% values of the gradient of the potential                              
    case 4
        %%  Potential 4 (Polynomial)
        V=(position.^4)-(2*(position.^2))+4;                               %% values of the potential on position                             
        gV=(4*(position.^3))-(4*position);                                 %% values of the gradient of the potential
    otherwise
        %%  potential  5 (Polynomial)
        V=(6*(position.^6))-(12*(position.^4))+(6*(position.^2))+(1/7);    %% values of the potential on position
        gV=(36*(position.^5))-(48*(position.^3))+(12*position);            %% values of the gradient of the potential
end
end