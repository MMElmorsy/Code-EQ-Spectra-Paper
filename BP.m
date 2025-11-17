
% =========================================================================
%  BP.m
%
%  BAND-PASS FILTERING AND BASELINE CORRECTION FOR SHAKE TABLE ACCELERATION DATA
%
%  DESCRIPTION
%  -------------------------------------------------------------------------
%  This function applies a zero-phase band-pass filter to raw acceleration
%  time-series recorded during shake table experiments. Shake tables typically
%  operate within a limited frequency bandwidth. This code is related to this paper:
% 
% "Benchmark Dataset from Centrifuge Shake Table Tests of 3D-Printed URM
% Structures for Seismic Model Validation" in Earthquake Spectra
%  
%  The filter is implemented in the frequency domain:
%     1. The acceleration signal is zero-padded to the next power of 2.
%     2. A Fast Fourier Transform (FFT) is computed.
%     3. A high-pass filter (low-cut) and/or low-pass filter (high-cut) is
%        constructed using the helper function FR.m
%     4. Forward and reverse filters are multiplied to produce a zero-phase
%        (non-causal) filter response.
%     5. The filtered spectrum is mirrored to enforce Hermitian symmetry.
%     6. Real IFFT is used to return to the time domain.
%
%  After filtering, the function computes velocity and displacement by
%  numerical integration (cumtrapz). Optional baseline-removal code is included
%  but commented out.
%
%  This function is intended for processing high-fidelity dynamic test data
%  where accurate integration to velocity and displacement is required.
%   
%
%  INPUTS
%  -------------------------------------------------------------------------
%  TO_accel : Vector
%       Raw acceleration time series (in units of g or m/s^2).
%
%  dt_TO : Scalar
%       Sampling interval (seconds).
%
%  flc : Scalar
%       Low-cut (high-pass) filter frequency in Hz.
%       Set flc = 0 to disable the high-pass filter.
%
%  fhc : Scalar
%       High-cut (low-pass) filter frequency in Hz.
%       Set fhc = 999 to disable the low-pass filter.
%
%  np : Integer
%       Filter order (defines steepness of frequency-domain taper).
%       Positive np → low-pass filtering
%       Negative np → high-pass filtering
%
%
%  OUTPUTS
%  -------------------------------------------------------------------------
%  TO_disp : Vector
%       Displacement time series obtained by double integration.
%
%  TO_vel : Vector
%       Velocity time series obtained by single integration.
%
%  TO_accel : Vector
%       Filtered acceleration time series.
%
%
%  NOTES
%  -------------------------------------------------------------------------
%  • The filtering is zero-phase (forward × reverse in the frequency domain),
%    meaning no phase distortion is introduced.
%
%  • The Nyquist component is manually set to zero; mirrored components ensure
%    a real-valued inverse FFT.
%
%  • The code uses numerical integration (cumtrapz), which is sensitive to low-
%    frequency drift; appropriate high-pass filtering is usually required for
%    meaningful displacement results.
%
%  • Uncomment the optional baseline-correction section if the displacement
%    output requires detrending.
%
%
%  DEPENDENCIES
%  -------------------------------------------------------------------------
%  FR.m : Generates the frequency-domain response used for the filter.
%  it is adopted from the code by Dr. Sinan Akkar
%  https://web.bogazici.edu.tr/sinan.akkar/index.php/usdp/utility-software-for-data-processing
%
%  AUTHOR / VERSIONING
%  -------------------------------------------------------------------------
%  Medhat Elmorsy, medhatelmorsy75@gmail.com, V1.0.0



function [TO_disp,TO_vel,TO_accel]=BP(TO_accel,dt_TO,flc,fhc,np)

TO_time = [0:1:length(TO_accel)-1]*dt_TO;   

%%%%%%%%%%%%%%%%%%%%%   Start of the filter and baseline correction %%%%%%%%%%%%%%%%%%%%%%%%
n1=nextpow2(length(TO_accel));
N=2^n1;

if length(TO_accel)>=N/2
    N=2*N;
end

accFD=fft(TO_accel,N); % Fourier transform of the accelerogram
df=1/(N*dt_TO);
f=df:df:(N/2)*df;
acc_filt_FD=zeros(1,N);

% Low-cut (high-pass) filtering
if flc==0  % No low-cut filtering
    acc_filt_FD_l=accFD(1:N/2)'; 
else
    npf=-np; % npf and npr are negative 
    npr=-np; % if high-pass (low-cut) filtering
    fc=flc;
    [filter_response_f]=FR(f,fc,npf);  % forward filtering response
    [filter_response_r1]=FR(f,fc,npr); % reverse filtering response
    filter_response_r=conj(filter_response_r1);
    filter_response_t= filter_response_f.*filter_response_r;  % total filter response
    acc_filt_FD_l=accFD(1:N/2)'.*filter_response_t; % multipy FT of acceleration data by filter response in FD
end

clear filter_response_f filter_response_r1 filter_response_r filter_response_t

% High-cut (low-pass) filtering
if fhc==999  % No hi-cut filtering
    acc_filt_FD(1:N/2)=acc_filt_FD_l;
else
    npf=np; % npf and npr are positive
    npr=np; % if low-pass (hi-cut) filtering
    fc=fhc;
    [filter_response_f]=FR(f,fc,npf);  % forward filtering response
    [filter_response_r1]=FR(f,fc,npr); % reverse filtering response
    filter_response_r=conj(filter_response_r1);
    filter_response_t= filter_response_f.*filter_response_r; % total filter response
    acc_filt_FD(1:N/2)=acc_filt_FD_l.*filter_response_t; % multipy acc data by filter response in FD
end

acc_filt_FD(N/2+1)=0;         %Set Nyquist value to zero

for j=2:N/2
    acc_filt_FD(N-j+2)=conj(acc_filt_FD(j)); % Fill the other half of the array
end

TO_accel=real(ifft(acc_filt_FD')); % Back to time domain
TO_accel=TO_accel(1:length(TO_time));
TO_vel = cumtrapz(dt_TO,TO_accel);          
TO_disp = cumtrapz(dt_TO,TO_vel);   

% p = polyfit(TO_time,TO_disp,1);
% % % p(3)=0;
% y = polyval(p,TO_time);
% TO_disp=TO_disp-transpose(y);
% % % [TO_disp]=taper(TO_disp,5,5);
% % 
% TO_vel = gradient(TO_disp,dt_TO);
% TO_accel=gradient(TO_vel,dt_TO);

%%%%%%%%%%%%%%%%%%%%%%%%%%%   End of the filter and Baseline correction  %%%%%%%%%%%%%%%%%%%%%%%%%

end