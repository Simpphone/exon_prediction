# Chr9 baseline

History was exported from the existing Keras History object in the Colab training notebook. The configuration captures the model and callback settings from the same session. The training curve PNG is the original Drive artifact from that run.

Training completed 20 epochs. ModelCheckpoint selected epoch 19 using maximum validation PR-AUC. EarlyStopping restored the weights from epoch 19. The results file records the logged metrics for the selected and final epochs. No test-set evaluation was found in the notebook output.

The best checkpoint is stored separately on Google Drive at `MyDrive/Chr9_Project/models/baseline_best.keras` (4,952,885 bytes). A separate final-epoch checkpoint was not located.
