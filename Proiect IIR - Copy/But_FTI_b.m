
%
%	File BUT_FTI.M
%
%	Function: BUT_FTI
%
%	Synopsis: [B,A] = But_FTI(w_p,w_s,Delta_p,Delta_s,Ts) ; 
%
%	Designs a low-pass discrete IIR filter of Butterworth class, 
%	by solving a design problem with specified tolerances. 
%	The design is realized by means of Tustin's (bilinear) 
%	discretizing transform Method. (See the theory on this matter.)
%
%	Inputs: w_p     = the relative passband upper limit 
%	                  (a number between 0 and 1); 
%	        w_s     = the relative stopband lower limit 
%	                  (a number between 0 and 1, at least equal to wp); 
%	        Delta_p = the tolerance in the passband (a number between 0 and 1); 
%	        Delta_s = the tolerance in the stopband (a number between 0 and 1); 
%	        Ts      = the sampling period required in the Tustin's method
%	                  (by default, Ts=2). 
%
%	Missing, empty or inconsistent inputs return empty or wrong output. 
%
%	Uses:	 WAR_ERR 
%
%	Authors: Bogdan DUMITRESCU & Dan STEFANOIU
%	Created: March 15, 2010 
%	Revised: July  10, 2019











%
% File But_FTI_b.m
%
%
% Function But_FTI_b
%
% Aceasta functie rezolva cerinta propusa la Proiectul IIR faza 1, punctul
% b. Scopul sau este modificarea functiei furnizate pe moodle (But_FTI, care
% proiecteaza un filtru trece jos IIR Butterworth folosind metoda tustin (biliniara))
% inlocuind transformarea clasica
%   s= (2/Ts)*((z-1)/(z+1)) (6.4)
% 
%    cu varianta ceruta in enunt
%
%      s= (1/Ts)*((z-1)/(z+1)) (6.35)
%
%
%	Inputs:  identice ca la functia But_FTI
%
%           w_p     = the relative passband upper limit 
%	                  (a number between 0 and 1); 
%	        w_s     = the relative stopband lower limit 
%	                  (a number between 0 and 1, at least equal to wp); 
%	        Delta_p = the tolerance in the passband (a number between 0 and 1); 
%	        Delta_s = the tolerance in the stopband (a number between 0 and 1); 
%	        Ts      = the sampling period required in the Tustin's method
%	                  (by default, Ts=2). 
%
%	Missing, empty or inconsistent inputs return empty or wrong output. 
%
%
%
%
%
% Functia pastreaza partea de ”Constants &Messages” si partea de ”Faults preventing” de la functia But_FTI
%Se schimba partea de filter design pentru a utiliza transformarea
%conform cerintei
%
%
% Aceasta functie a fost realizata cu ajutorul rezolvarii pentru quizul de
% laborator pentru proiect, demonstratia pe hartie este atasata in
% documentul explicativ pdf
%



function [B,A] = But_FTI_b(w_p,w_s,Delta_p,Delta_s,Ts)
% Constants & Messages 
% ~~~~~~~~~~~~~~~~~~~~
	FN = '<BUT_FTI>: ' ;
	E1 = [FN 'Missing, empty or inconsistent input data => empty outputs. Exit.'] ; 
%
% Faults preventing
% ~~~~~~~~~~~~~~~~~
	B = [] ; 
	A = [] ; 
	if (nargin < 3)
	   war_err(E1) ;
	   return ; ; 
	end ; 
	w_p = abs(w_p(1)) ; 
	if (w_p < eps) || (w_p >= (1-eps))
	   war_err(E1) ;
	   return ; ; 
	end ; 
	w_s = abs(w_s(1)) ; 
	if (w_s < eps) || (w_s >= (1-eps))
	   war_err(E1) ;
	   return ; ; 
	end ; 
	Delta_p = abs(Delta_p(1)) ; 
	if (Delta_p < eps) || (Delta_p >= (1-eps))
	   war_err(E1) ;
	   return ; ; 
	end ; 
	if (nargin < 4)
	   Delta_s = Delta_p ;
	end ; 
	Delta_s = abs(Delta_s(1)) ; 
	if (Delta_s < eps) || (Delta_s >= (1-eps))
	   war_err(E1) ;
	   return ; ; 
	end ; 
	if (w_p > w_s)
	   FN = w_p ; 
	   w_p = w_s ; 
	   w_s = FN ; 
	end ; 
	if (nargin < 5)
	   Ts = 2 ; 
	end ; 
	Ts = abs(Ts(1)) ; 
	if (Ts < eps)
	   Ts = 2 ; 
	end ;



%
% Filter design
%Step 1

w_p= (1/Ts) * tan(w_p*pi/2); %Omega_p
w_s= (1/Ts) * tan(w_s*pi/2); %Omega_s

Mp= 1- Delta_p;
FN= (1-Mp^2)/(Mp^2);
Delta_s= Delta_s^2;

M = ceil( log((1-Delta_s)/Delta_s/FN) / (2*log(w_s/w_p)) );
Omega_c = w_p / (FN^(1/(2*M)));

%Step 2
FN = Omega_c * exp(1j * (M + (1:2:(2*M))) * pi/(2*M));


%Step 3
FN=FN*Ts;
E1=1-FN;


B = real(prod(-FN./E1) * poly(-ones(1,M))); %numaratorul si numitorul H(z)
A = real(poly((1 + FN)./E1));

%
% END
%


end