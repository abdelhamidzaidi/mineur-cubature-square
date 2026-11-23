R = QQ[W10,A10,W11,A11,W20,A20,W30,S30,P30, MonomialOrder=>GRevLex];
I = ideal(W10 + W11 + W20 + W30 - 4,3*A10*W10 + 3*A11*W11 + 6*A20*W20 + 3*S30*W30 - 8,9*A20^2*W20 + 9*P30*W30 - 4,5*A10^2*W10 + 5*A11^2*W11 + 10*A20^2*W20 - 10*P30*W30 + 5*S30^2*W30 - 8,30*A20^3*W20 + 15*P30*S30*W30 - 8,25*A20^4*W20 + 25*P30^2*W30 - 4,7*A10^3*W10 + 7*A11^3*W11 + 14*A20^3*W20 - 21*P30*S30*W30 + 7*S30^3*W30 - 8,42*A20^4*W20 - 42*P30^2*W30 + 21*P30*S30^2*W30 - 8,9*A10^4*W10 + 9*A11^4*W11 + 18*A20^4*W20 + 18*P30^2*W30 - 36*P30*S30^2*W30 + 9*S30^4*W30 - 8);
G = flatten entries gens gb I;
f = openOut "m2cmp/m2_k4_0211.txt"; scan(G, g -> f << toString g << endl); close f;
exit 0
