# Required packages:
# pip install wfdb pandas numpy
import os
import numpy as np
import pandas as pd
import wfdb

# FOLDER CONTAINING MIT-BIH RECORDS

DATA_DIR = "mitb 20 records"

# RECORDS TO USE

records = [
    "100", "101", "103", "105", "106",
    "108", "109", "111", "112", "113",
    "114", "115", "116", "118", "119",
    "121", "122", "123", "124", "200"
]

# ECG SEGMENT SETTINGS

before = 100
after = 150
segment_length = before + after

# LABEL SETTINGS

normal_labels = ["N"]

excluded_labels = [
    "+", "~", "|", "!", "[", "]", '"', "x"
]

# NORMALIZATION FUNCTION

def normalize_signal(signal):

    signal = np.array(signal)

    mean = np.mean(signal)
    std = np.std(signal)

    if std == 0:
        return signal - mean

    return (signal - mean) / std

# STORE ALL ECG BEATS

all_beats = []

# LOOP THROUGH RECORDS

for record_id in records:

    print(f"\nProcessing record {record_id}...")

    record_path = os.path.join(DATA_DIR, record_id)

    # Read ECG signal
    record = wfdb.rdrecord(record_path)

    # Read annotations
    annotation = wfdb.rdann(record_path, "atr")

    # First ECG channel
    ecg_signal = record.p_signal[:, 0]

    beat_counter = 0

    # Loop through annotations
    for sample, label in zip(annotation.sample,
                             annotation.symbol):

        # Skip unwanted labels
        if label in excluded_labels:
            continue

        start = sample - before
        end = sample + after

        # Avoid boundary problems
        if start < 0 or end > len(ecg_signal):
            continue

        beat = ecg_signal[start:end]

        # Ensure same segment length
        if len(beat) != segment_length:
            continue

        # Normalize beat
        beat = normalize_signal(beat)

        # Classify beat
        beat_class = (
            "Normal"
            if label in normal_labels
            else "Abnormal"
        )

        # Create row
        row = {
            "record_id": record_id,
            "beat_id": beat_counter,
            "label": label,
            "class": beat_class
        }

        # Add ECG values
        for i in range(segment_length):
            row[f"x{i+1}"] = beat[i]

        all_beats.append(row)

        beat_counter += 1

# CREATE DATAFRAME

print("\nCreating dataframe...")

df = pd.DataFrame(all_beats)

# SAVE CSV

output_file = "all_ecg_beats.csv"
df.to_csv(output_file, index=False)

# SUMMARY

print("\nCSV successfully created!")
print(f"\nSaved file: {output_file}")

print("\nClass distribution:")
print(df["class"].value_counts())

print("\nLabel distribution:")
print(df["label"].value_counts())

# CREATE BALANCED DATASET

normal_df = df[df["class"] == "Normal"]
abnormal_df = df[df["class"] == "Abnormal"]

#  Randomly sample normal beats for class balancing
normal_sample = normal_df.sample(
    n=len(abnormal_df),
    random_state=42
)

# Combine balanced data
balanced_df = pd.concat(
    [normal_sample, abnormal_df]
)

# Shuffle rows
balanced_df = balanced_df.sample(
    frac=1,
    random_state=42
)

# Save balanced dataset
balanced_df.to_csv(
    "balanced_ecg_beats.csv",
    index=False
)

print("\nBalanced dataset created!")
print(balanced_df["class"].value_counts())
