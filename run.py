import subprocess

alpha_values = [1, 0.1, 0.01, 0.005, 0.001, 0.0005, 0.0001]

for i, alpha in enumerate(alpha_values):
    subprocess.run([
        "python", "main.py",
        "--config", "sim_test.json",
        "--sim_id", str(i),
        "--alpha_1", str(alpha)
    ])