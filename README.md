# Multiple Myeloma prediction on GSE6477 dataset

Follow these steps to download the dataset, unzip the file, convert it to CSV, and run the analysis notebook.

## Step 1: Download the Data

1. Visit the following [FTP link](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE6nnn/GSE6477/matrix/) to download the dataset.

2. Download the `.gz` file (it will be a compressed file containing the data).

## Step 2: Move the File to the Root of the Repository

Once you've downloaded the `.gz` file, move it to the **root directory** of this repository. Your file structure should look something like this:

```
root/
    ├── GSE6477_series_matrix.txt.gz
    ├── gz_unzipper.py
    ├── txt_to_csv.py
    ├── main.ipynb
    └── README.md
```

## Step 3: Unzip the File

1. Locate the `gz_unzipper.py` script in your repository.

2. Open a terminal (or command prompt) and navigate to the root directory of your repository.

3. Run the script to unzip the `.gz` file:

   ```bash
   python gz_unzipper.py
   ```

   This will unzip the file and create the uncompressed file in the same directory.

## Step 4: Convert the TXT File to CSV

1. After unzipping, you should have a `.txt` file. To convert this file to CSV:

2. Locate the `txt_to_csv.py` script.

3. Run the script by executing the following command in your terminal:

   ```bash
   python txt_to_csv.py
   ```

   This will generate a `.csv` version of the dataset in the same directory.

## Step 5: Run the Jupyter Notebook

Run the `main.ipynb` notebook:

Once the notebook is open, you can execute the cells by clicking the "Run All" button in the toolbar or by pressing Ctrl + Enter for each cell.
---

### Summary of Commands

Here’s a quick recap of the key commands:

1. **Unzip the file**:

   ```bash
   python gz_unzipper.py
   ```

2. **Convert TXT to CSV**:

   ```bash
   python txt_to_csv.py
   ```

3. **Run the notebook**:

   ```bash
   jupyter notebook
   ```

---