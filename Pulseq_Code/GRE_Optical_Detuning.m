%% GRE sequence with optical detuning trigger
% 2D RF-spoiled gradient-echo sequence for optical detuning.
% Based on the Pulseq gradient-echo example.
%
% Modified to generate a digital trigger for controlling
% the MEMS-based optical switch during RF transmission.
%
% Imaging parameters:
% TR/TE = 33/10 ms
% Flip angle = 15 deg
% FOV = 256 x 256 mm^2
% Matrix = 256 x 256
% Slice thickness = 3 mm
%
% Requires the Pulseq MATLAB toolbox.
%%

%% set system limits
sys = mr.opts('MaxGrad', 22, 'GradUnit', 'mT/m', ...
    'MaxSlew', 120, 'SlewUnit', 'T/m/s', ... 
    'rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6, 'adcDeadTime', 10e-6);


seq=mr.Sequence(sys);           % Create a new sequence object
fov=256e-3; Nx=256; Ny=Nx;      % Define FOV and resolution
alpha=15;                       % flip angle = 15° for phantom % FA60 for invivo
sliceThickness=3e-3;            % slice
TR=25e-3;                       % repetition time TR 
TE=10e-3;                        % echo time TE    
nRep=1;
% more in-depth parameters
rfSpoilingInc=117;              % RF spoiling increment
roDuration=3.2e-3;              % ADC duration

pad     = 8e-3;         % additional padding before RF





%% Create alpha-degree slice selection pulse and gradient
[rf, gz] = mr.makeSincPulse(alpha*pi/180,sys,'Duration',3e-3,...
    'SliceThickness',sliceThickness,'apodization',0.42,'timeBwProduct',4,...
    'use','excitation');

%% Define other gradients and ADC events
deltak=1/fov;
gx = mr.makeTrapezoid('x',sys,'FlatArea',Nx*deltak,'FlatTime',roDuration);
adc = mr.makeAdc(Nx,sys,'Duration',gx.flatTime,'Delay',gx.riseTime);
gxPre = mr.makeTrapezoid('x',sys,'Area',-gx.area/2,'Duration',1e-3);
gzReph = mr.makeTrapezoid('z',sys,'Area',-gz.area/2,'Duration',1e-3);
phaseAreas = ((0:Ny-1)-Ny/2)*deltak;
gyPre = mr.makeTrapezoid('y',sys,'Area',max(abs(phaseAreas)),'Duration',mr.calcDuration(gxPre));
peScales=phaseAreas/gyPre.area;
        

% gradient spoiling
gxSpoil=mr.makeTrapezoid('x',sys,'Area',2*Nx*deltak);
gzSpoil=mr.makeTrapezoid('z',sys,'Area',4/sliceThickness);

% Calculate timing
delayTE=ceil((TE - mr.calcDuration(gxPre) - gz.fallTime - gz.flatTime/2 ...
    - mr.calcDuration(gx)/2)/seq.gradRasterTime)*seq.gradRasterTime;
delayTR=ceil((TR - mr.calcDuration(gz) - mr.calcDuration(gxPre) ...
    - mr.calcDuration(gx) - delayTE)/seq.gradRasterTime)*seq.gradRasterTime;
assert(all(delayTE>=0));
assert(all(delayTR>=mr.calcDuration(gxSpoil,gzSpoil)));

rf_phase=0;
rf_inc=0;

%% RF&Gz delay
% add delay to rf to have [delay + rf + delay] in order to center rf and triggerr

rf.delay = rf.delay + pad;
gz.delay = gz.delay + pad;

%% Generate a digital trigger

trig = mr.makeDigitalOutputPulse('ext1','duration', mr.calcDuration(rf));


%%
% Loop over phase encodes and define sequence blocks
for nn=1:nRep
for i=1:Ny
    for c=1:length(TE)
        
        rf.phaseOffset=rf_phase/180*pi;
        adc.phaseOffset=rf_phase/180*pi;
        rf_inc=mod(rf_inc+rfSpoilingInc, 360.0);
        rf_phase=mod(rf_phase+rf_inc, 360.0);
        
        
        seq.addBlock(rf,gz,trig);
        seq.addBlock(gxPre,mr.scaleGrad(gyPre,peScales(i)),gzReph);
        seq.addBlock(mr.makeDelay(delayTE(c)));
        seq.addBlock(gx,adc);
        
        seq.addBlock(mr.makeDelay(delayTR(c)),gxSpoil,mr.scaleGrad(gyPre,-peScales(i)),gzSpoil)
    end
end
end
%% check whether the timing of the sequence is correct
[ok, error_report]=seq.checkTiming;

if (ok)
    fprintf('Timing check passed successfully\n');
else
    fprintf('Timing check failed! Error listing follows:\n');
    fprintf([error_report{:}]);
    fprintf('\n');
end

%% prepare sequence export
seq.setDefinition('FOV', [fov fov sliceThickness]);
seq.setDefinition('Name', 'gre');
seq.setDefinition('FA',alpha);
seq.setDefinition('TE',TE);
seq.setDefinition('TR_Set',TR);
seq.setDefinition('TR_Real',TR+pad);
seq.setDefinition('Nx',Nx);
seq.setDefinition('Ny',Ny);
seq.setDefinition('sliceThickness',sliceThickness);






% seq.write('.seq')       % Write to pulseq file

%% plot sequence and k-space diagrams

seq.plot('timeRange', [0 5]*TR);


%% very optional slow step, but useful for testing during development e.g. for the real TE, TR or for staying within slewrate limits  

% rep = seq.testReport;
% fprintf([rep{:}]);

