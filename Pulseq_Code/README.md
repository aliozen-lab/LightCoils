# Pulseq Sequences for Optical Detuning

This directory contains the GRE and TSE Pulseq sequence scripts used in the optical detuning experiments described in the manuscript *"Light Coils: MRI with Fully Optical Data and Power Transmission"*.

The sequences incorporate external trigger events to synchronize optical detuning of the receive coil with RF transmission.

## 1. System requirements

### Software dependencies

- MATLAB R2024a (MathWorks)
- Pulseq v1.5.1 (https://github.com/pulseq/pulseq)

### Tested environment

- Operating system: Windows 11
- MATLAB R2024a
- Pulseq v1.5.1

### Hardware requirements

No specialized hardware is required for sequence generation on a desktop computer.

Experimental execution of the generated sequences requires a Pulseq-compatible MRI system and the optical detuning hardware described in the manuscript. The experiments were performed on a 3 T MAGNETOM Cima.X system (Siemens Healthineers).

## 2. Installation guide

1. Install MATLAB and the Pulseq MATLAB toolbox.
2. Add the Pulseq MATLAB toolbox to the MATLAB search path.
3. Download the sequence scripts from this repository.
4. Open the scripts in MATLAB.


Typical setup time: 15 minutes, assuming MATLAB is already installed.

## 3. Demo

Run either the GRE or TSE sequence script in MATLAB using the predefined imaging and timing parameters.

No input dataset is required.

### Expected output

A Pulseq sequence file (.seq) containing the RF pulses, gradients, acquisition events, and external trigger events for optical detuning.

### Expected runtime

Approximately 10 seconds on a standard desktop computer.

## 4. Instructions for use

The imaging parameters and trigger timing can be configured directly within the MATLAB scripts. The generated sequence files can be executed on a compatible MRI system equipped with the appropriate Pulseq interpreter.

The trigger timing must be adapted to the switching characteristics of the optical detuning hardware and verified before experimental use.

Further details on the experimental configuration, imaging parameters, and optical detuning procedure are provided in the Methods section of the manuscript.

## Reference

For further information on the Pulseq framework, please refer to:

Layton, K. J. et al. Pulseq: A rapid and hardware-independent pulse sequence prototyping framework. Magnetic Resonance in Medicine 77, 1544–1552 (2017).

https://github.com/pulseq/pulseq
