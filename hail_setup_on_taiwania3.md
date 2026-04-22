# Hail setup

- [Create Conda Environment](#create-a-conda-environment-for-hail)

- [Initialize Hail](#initialize-hail-with-spark)
    - [Configure OpenBLAS & LAPACK](#★configure-openblas-and-lapack-libraries)
    - [Initialize Hail with Spark](#initialize-hail-with-spark)
    - [Set default reference genome](#set-default-reference-genome)

- [Access SparkUI](#access-sparkui-from-a-local-machine-using-ssh-port-forwarding)

# Create a Conda Environment for Hail


```bash
conda env create -f hail_env.yml
```

• hail_env is the name of the environment.

• Python **3.9** is used for compatibility with Hail.

```bash
conda activate hail_env
```

---
# Initialization and configuration

- Can simply import the function `initialize_hail()` to initialize Hail and set up configuration.
	- Please remember to change the path to dependent libraries (see [Configure OpenBLAS & LAPACK](#★configure-openblas-and-lapack-libraries))
	- Remember to specify the partition used for analysis.

```python
from resources.utils import initialize_hail

# Initialize Hail with the correct settings
hl = initialize_hail(partition="ngs92G")
```
---

This setup configures **Apache Spark** and **Hail** to use different **Taiwania3 partitions** efficiently by adjusting memory, CPU cores, and parallelism settings.

It ensures that:

• Each **partition** has an optimized resource allocation.

• **BLAS/LAPACK libraries** are correctly linked for performance.

• **Memory overhead** is managed to prevent Spark crashes.

• **Hail initializes with the correct settings**.

## ★Configure OpenBLAS and LAPACK Libraries

Since **Hail relies on numerical computing libraries**, the script sets up **OpenBLAS and LAPACK** paths inside the Conda environment:

```python
# Use the specific path to OpenBLAS
conda_lib_path = "/home/u4432941/.conda/envs/hail_env/lib"
libblas_path = os.path.join(conda_lib_path, "libblas.so")
liblapack_path = os.path.join(conda_lib_path, "liblapack.so")
```

- The path should be your conda environment.

## Initialize Hail with Spark

```python
hl.init(
    master=f'local[{config["cores"]}]',  # Use explicit core count
    spark_conf=spark_conf,
    log=log_file,
    tmp_dir='/staging/biology/u4432941/twb_gnomad_qc/tmp',
)
```

## Set default reference genome

- Google Cloud Storage (GCS) access is not available if running on Taiwania3.

- Using a **locally stored FASTA file** to ensure compatibility without GCP.

```python
# Load GRCh38 reference genome
rg = hl.get_reference('GRCh38')
rg.add_sequence(
        '/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta',
        '/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta.fai'
)
hl.default_reference("GRCh38")
```

- This ensures that all **reference-dependent operations** in Hail **automatically use GRCh38 with the correct sequences**.

---

# Access SparkUI from a Local Machine Using SSH Port Forwarding

| **Task**                    | **Command**                                                     |
| --------------------------- | --------------------------------------------------------------- |
| Basic SSH Tunnel            | `ssh -N -L 4040:cpn3859:4040 your_username@your_server_address` |
| Alternative Local Port      | `ssh -N -L 5050:cpn3859:4040 username@t3-c4.nchc.org.tw`        |
| Check Used Ports            | `lsof -i :4040`                                                 |
| Kill a Process on Port 4040 | `kill -9 <PID>`                                                 |


When running **Apache Spark** on a remote server, SparkUI is often hosted on a **server-only accessible port (e.g., 4040)**. To view SparkUI on your **local machine**, you need to **tunnel** the remote port to your computer using SSH port forwarding.

## Step 1: Identify the SparkUI URL

After starting your Spark job on the **server**, you will see a log message like:

```
SparkUI available at http://cpn3859:4040
```

• cpn3859 is the **server’s hostname**.
• 4040 is the **SparkUI port**.


## Step 2: Open an SSH Tunnel

On your **local machine**, open a terminal and run the following command:

```
ssh -N -L 4040:cpn3859:4040 username@t3-c4.nchc.org.tw
```


• `-N`: Do not execute a remote command (only for port forwarding).

• `-L 4040:cpn3859:4040`:
	• Forward **local port 4040** → **remote server cpn3859:4040**.
	• username@t3-c4.nchc.org.tw:
  

💡 **Tip:** If 4040 is **already in use** on your local machine, use another port, e.g.:

```
ssh -N -L 5050:cpn3859:4040 username@t3-c4.nchc.org.tw
```

Then, access SparkUI at http://localhost:5050.



## Step 3: Access SparkUI from a Browser

Once the SSH tunnel is running, open the web browser and go to:

```
http://localhost:4040
```

You should now see the **Spark Web UI** as if it were running locally!


