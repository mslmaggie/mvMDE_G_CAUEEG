import os
import sys
import json
import numpy as np
import pandas as pd
from scipy.io import savemat

from pprint import pprint

# ---------------------------------------------------------
# Paths & environment setup
# ---------------------------------------------------------
current_dir = os.path.dirname(os.path.abspath(__file__))
data_path = os.path.join(current_dir, '..', 'local', 'dataset', 'caueeg-dataset')

# Add parent directory so local modules can be imported
parent_dir = os.path.dirname(current_dir)
sys.path.insert(0, parent_dir)

from datasets.caueeg_script import *
from torchvision import transforms

# ---------------------------------------------------------
# Read annotation file to identify channel indices
# ---------------------------------------------------------
anno_path = os.path.join(data_path, 'annotation.json')
with open(anno_path, 'r') as json_file:
    annotation = json.load(json_file)

signal_headers = annotation['signal_header']

# Identify channels to drop
channel_ekg    = signal_headers.index('EKG')
channel_photic = signal_headers.index('Photic')

print('channel_ekg:', channel_ekg)
print('channel_photic:', channel_photic)

# ---------------------------------------------------------
# Signal transformation pipeline
# ---------------------------------------------------------
# Drop photic stimulation channel
transform = transforms.Compose([
    EegDropChannels([channel_photic]),
])

# ---------------------------------------------------------
# Load full CAUEEG dataset
# ---------------------------------------------------------
config_data, full_eeg_dataset = load_caueeg_full_dataset(
    dataset_path=data_path,
    load_event=False,
    file_format='feather',
    transform=transform
)

# Inspect a few samples
pprint(full_eeg_dataset[0])
print('\n' + '-' * 100 + '\n')
pprint(full_eeg_dataset[3])
print('\n' + '-' * 100 + '\n')

# ---------------------------------------------------------
# Collect signals and metadata by subject serial
# ---------------------------------------------------------
signals = {}
labels  = {}
ages    = {}
serials = {}

for data in full_eeg_dataset:
    serial = data['serial']
    signals[serial] = data['signal']
    labels[serial]  = data['symptom']
    ages[serial]    = data['age']
    serials[serial] = serial

# ---------------------------------------------------------
# Count subjects per diagnostic group
# ---------------------------------------------------------
normal_count   = 0
dementia_count = 0
mci_count      = 0

for label in labels.values():
    if 'normal' in label:
        normal_count += 1
    elif 'dementia' in label:
        dementia_count += 1
    elif 'mci' in label:
        mci_count += 1

print(f'Normal: {normal_count}')
print(f'Dementia: {dementia_count}')
print(f'MCI: {mci_count}')

# ---------------------------------------------------------
# Create output directory structure
# ---------------------------------------------------------
output_root = os.path.join(current_dir, 'output')
normal_dir  = os.path.join(output_root, 'normal')
mci_dir     = os.path.join(output_root, 'mci')
dementia_dir= os.path.join(output_root, 'dementia')

for d in [output_root, normal_dir, mci_dir, dementia_dir]:
    os.makedirs(d, exist_ok=True)

# ---------------------------------------------------------
# Save signals as MATLAB (.mat) files by group
# ---------------------------------------------------------
normal_count   = 0
dementia_count = 0
mci_count      = 0

for data in full_eeg_dataset:
    signal = data['signal']
    label  = data['symptom']
    age    = data['age']
    serial = data['serial']

    # Determine destination folder
    if label[0] == 'normal':
        save_dir = normal_dir
        normal_count += 1
    elif label[0] == 'dementia':
        save_dir = dementia_dir
        dementia_count += 1
    elif label[0] == 'mci':
        save_dir = mci_dir
        mci_count += 1
    else:
        continue

    # Save MATLAB file
    file_path = os.path.join(save_dir, f'{serial}.mat')
    savemat(file_path, {
        'signal': signal,
        'label': label,
        'age': age,
        'serial': serial
    })

# ---------------------------------------------------------
# Final sanity checks
# ---------------------------------------------------------
print(f'Normal: {normal_count}')
print(f'Dementia: {dementia_count}')
print(f'MCI: {mci_count}')

print(f'Normal files: {len(os.listdir(normal_dir))}')
print(f'Dementia files: {len(os.listdir(dementia_dir))}')
print(f'MCI files: {len(os.listdir(mci_dir))}')
