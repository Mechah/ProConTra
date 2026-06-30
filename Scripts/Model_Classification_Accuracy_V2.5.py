import os
import pandas as pd
from scipy.stats import chi2_contingency
from sklearn.metrics import roc_curve, auc
import matplotlib.pyplot as plt
import seaborn as sns
def read_labels(file_path):
    labels = {}
    with open(file_path, 'r') as f:
        for line in f:
            # Skip lines starting with '#' or containing 'Identifier'
            if line.startswith('#') or 'Identifier' in line:
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 3:  # Check for at least three parts (identifier, label, confidence)
                identifier, label, confidence_str = parts[0], parts[1], parts[2]
                #print(f'{identifier}, {label}, {confidence_str}')
                try:
                    # Convert the confidence score to a float and store it with the label
                    labels[identifier] = (label, float(confidence_str))
                except ValueError as e:
                    print(f"Error converting confidence to float for identifier '{identifier}': {e}")
    return labels


def calculate_metrics_and_scores(true_labels, predicted_labels, positive_label, negative_label, confidence_threshold=0.6):
    TP = TN = FP = FN = 0
    true_binary = []
    scores = []
    below_threshold_count = 0  # Variable to count predictions below threshold

    for identifier, (true_label, _) in true_labels.items():
        if identifier in predicted_labels:
            predicted_label, confidence = predicted_labels[identifier]

            # Check if the prediction confidence is above the threshold
            if confidence >= confidence_threshold:
                true_binary.append(1 if true_label == positive_label else 0)
                scores.append(confidence if predicted_label == positive_label else 1 - confidence)

                if true_label == positive_label and predicted_label == positive_label:
                    TP += 1
                elif true_label == negative_label and predicted_label == negative_label:
                    TN += 1
                elif true_label == negative_label and predicted_label == positive_label:
                    FP += 1
                elif true_label == positive_label and predicted_label == negative_label:
                    FN += 1
            else:
                # Count this prediction as below threshold
                below_threshold_count += 1
                print(f'Prediction for identifier {identifier} below threshold: {confidence} with label: {predicted_label}')
        else:
            print(f'Identifier not found in predictions: {identifier}')

    sensitivity, specificity, precision, recall, f1_score = calculate_performance_metrics(TP, TN, FP, FN)

    print(f'Number of predictions below threshold ({confidence_threshold}): {below_threshold_count}')
    print(f'Number of predictions above threshold ({confidence_threshold}): { len(true_labels) - below_threshold_count}')

    return TP, TN, FP, FN, sensitivity, specificity, precision, recall, f1_score, true_binary, scores,





def calculate_performance_metrics(TP, TN, FP, FN):
    sensitivity = TP / (TP + FN) if TP + FN > 0 else 0
    specificity = TN / (TN + FP) if TN + FP > 0 else 0
    precision = TP / (TP + FP) if TP + FP > 0 else 0
    recall = sensitivity
    f1_score = 2 * (precision * recall) / (precision + recall) if precision + recall > 0 else 0
    return sensitivity, specificity, precision, recall, f1_score


def calculate_classical_accuracy(TP, TN, FP, FN):
    total = TP + TN + FP + FN
    if total == 0:
        return 0

    accuracy = (TP + TN) / total
    return accuracy

def read_phenotype_labels(file_path):
    labels = {}
    with open(file_path, 'r') as f:
        for line in f:
            # Skip lines starting with '#' or containing 'Identifier'
            if line.startswith('#') or 'Identifier' in line:
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 2:  # Check for at least two parts (identifier, label)
                identifier, label = parts[0], parts[1]
                # Assign label with a confidence of 1
                labels[identifier] = (label, 1.0)
            else:
                print(f"Line with unexpected format: {line}")
    return labels

def plot_heatmap(TP, TN, FP, FN, outpath):
    """
    :param TP:
    :param TN:
    :param FP:
    :param FN:
    :param outpath:
    """
    data = [[TP, FP], [FN, TN]]
    df = pd.DataFrame(data, columns=["Positive", "Negative"],
                      index=["Positive", "Negative"])

    # Color palette
    cmap = sns.cubehelix_palette(light=0.95, dark=0.15, as_cmap=True)

    plt.figure(figsize=(8, 6))  # Adjust the figure size as needed


    # Draw the heatmap
    ax = sns.heatmap(df, annot=True, cmap=cmap, fmt="g")


    # Set x-axis and y-axis labels
    ax.set_xlabel('Predicted Label')
    ax.set_ylabel('True Label')

    plt.title("Confusion Matrix")
    plt.savefig(f'{outpath}/predict_heat_map.png')
    # plt.show()

def plot_p_value_histogram(prediction_file_path, outpath, num_bins=30):
    """
    Plots a histogram of p-values from a prediction file.

    Args:
    - prediction_file_path (str): Path to the prediction file (TSV format) with a "Confidence" column.
    - p_value_range (tuple): Range of p-values to include in the histogram (default is 0.5 to 1).
    - num_bins (int): Number of bins for the histogram (default is 20).

    Returns:
    - None: Displays the histogram.
    """
    # Read the prediction file into a DataFrame (assuming it's a TSV file)
    df = pd.read_csv(prediction_file_path, sep='\t', skiprows=[0])

    # Extract the p-values from the "Confidence" column
    p_values = df['Confidence']

    plt.figure(figsize=(8, 6))  # Adjust the figure size as needed

    # Create a histogram
    plt.hist(p_values, bins=num_bins, range=(0.5, 1))
    plt.xlabel('P-Value')
    plt.ylabel('Number of Genomes')
    plt.title(f'Confidence')

    # Show the histogram
    plt.savefig(f'{outpath}/Confidence_plot.png')

def calculate_likelihood_ratios(sensitivity, specificity):
    LR_plus = sensitivity / (1 - specificity) if specificity != 1 else float('inf')
    LR_minus = (1 - sensitivity) / specificity if specificity != 0 else 0
    return LR_plus, LR_minus

if __name__ == "__main__":
    dir_path = '../../results/PhenDB_Sporulation/aai_split2'
    TAG = ('spor1.1')
    test_phenotype_path = os.path.join(dir_path, f'test_phenotype_{TAG}.tsv')
    test_prediction_path = os.path.join(dir_path, f'{TAG}.test_prediction.tsv')
    positive_label = "YES"
    negative_label = "NO"
    confidence_threshold = 0.5
    

    true_labels = read_phenotype_labels(test_phenotype_path)
    print(true_labels)
    predicted_labels = read_labels(test_prediction_path)
    print(predicted_labels)
    TP, TN, FP, FN, sensitivity, specificity, precision, recall, f1_score, true_binary, scores = calculate_metrics_and_scores(
        true_labels, predicted_labels, positive_label, negative_label, confidence_threshold)

    classical_accuracy = calculate_classical_accuracy(TP, TN, FP, FN)
    print(f'Classification Accuracy: {classical_accuracy:.2f}')
    print(f"Sensitivity/TPR: {sensitivity:.2f}")
    print(f"Specificity/TNR: {specificity:.2f}")

    LR_plus, LR_minus = calculate_likelihood_ratios(sensitivity, specificity)
    print(f'LR+: {LR_plus:.2f}')
    print(f'LR-: {LR_minus:.2f}')


    # defining the table
    data = [[TP, FN], [FP, TN]]
    stat, p, dof, expected = chi2_contingency(data)

    plot_p_value_histogram(test_prediction_path, dir_path)
    plot_heatmap(TP, TN, FP, FN, dir_path)


    # interpret p-value
    alpha = 0.05
    print("p value is " + str(p))
    if p <= alpha:
        print('Not a random guesser (reject H0)')
    else:
        print('Model is a random guesser (H0 holds true)')

    print(f"Number of samples in true labels: {len(true_labels)}")
    print(f"Number of samples in predicted labels: {len(predicted_labels)}")

    # Ensure that the identifiers in true labels have corresponding predictions in predicted labels
    missing_identifiers = [identifier for identifier in true_labels if identifier not in predicted_labels]
    if missing_identifiers:
        print(f"Warning: Missing predictions for identifiers: {missing_identifiers}")

    # ROC Curve
    fpr, tpr, thresholds = roc_curve(true_binary, scores)
    roc_auc = auc(fpr, tpr)

    #print(tpr)
    #print(sensitivity)

    plt.figure()
    plt.plot(fpr, tpr, color='darkorange', lw=2, label=f'ROC curve (area = {roc_auc:.2f})')
    plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')
    plt.xlim([0.0, 1.0])
    plt.ylim([0.0, 1.05])
    plt.xlabel('False Positive Rate')
    plt.ylabel('True Positive Rate')
    plt.title('Receiver Operating Characteristic')
    plt.legend(loc="lower right")
    plt.savefig(os.path.join(dir_path, f'ROC_curve'))



