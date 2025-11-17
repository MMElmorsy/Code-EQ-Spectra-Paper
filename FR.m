function [filt_response]=FR(f,fc,np)

%npf and npr are negative if high-pass filter(low-cut) is done
%np=npf for forward filtering and np=npr for reverse filtering

if fc==0                                    %if cut off frequency is equal to zero, Filter response = 1.0
    filt_response=ones(1,length(f));
else

N=abs(np);                       %np might be negative in case of high-pass filter(low-cut)
nrmf=sqrt(-1)*f/fc;

if np<0                      %high-pass filter(low-cut)
    S0=1./nrmf;
else
    S0=nrmf;                 %low-pass filter(high-cut)
end
  
for k=1:N
    S(k)=exp(pi*sqrt(-1)*(0.5+((2*k-1)/(2*N)))); 
end

T(1,:)=S0-S(1);

for i=2:N
    T(i,:)=(S0-S(i)).*T(i-1,:);
end

filt_response=1./T(N,:);

end

return

