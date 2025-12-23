# import os
# import DeepPurpose

# # Get the actual DeepPurpose module path
# deeppurpose_path = os.path.dirname(DeepPurpose.__file__)
# print(f"DeepPurpose installation path: {deeppurpose_path}")

# # Check for pre-trained model directories
# pretrained_dirs = ['Davis', 'KIBA', 'BindingDB']
# for dir_name in pretrained_dirs:
#     dir_path = os.path.join(deeppurpose_path, 'data', dir_name)
#     if os.path.exists(dir_path):
#         print(f"Found directory: {dir_path}")
#         for file in os.listdir(dir_path):
#             print(f"  - {file}")
#     else:
#         print(f"Directory not found: {dir_path}")

# import os
# import DeepPurpose

# deeppurpose_path = os.path.dirname(DeepPurpose.__file__)
# print(f"DeepPurpose installation path: {deeppurpose_path}")

# pretrained_dirs = ['Davis', 'KIBA', 'BindingDB']
# for dir_name in pretrained_dirs:
#     dir_path = os.path.join(deeppurpose_path, 'data', dir_name)
#     if os.path.exists(dir_path):
#         print(f"Found directory: {dir_path}")
#         for file in os.listdir(dir_path):
#             print(f"  - {file}")
#     else:
#         print(f"Directory not found: {dir_path}")

import os
import DeepPurpose

deeppurpose_path = os.path.dirname(DeepPurpose.__file__)
print(f"DeepPurpose installation path: {deeppurpose_path}")

pretrained_dirs = ['Davis', 'KIBA', 'BindingDB']
for dir_name in pretrained_dirs:
    dir_path = os.path.join(deeppurpose_path, 'data', dir_name)
    if os.path.exists(dir_path):
        print(f"Found directory: {dir_path}")
        for file in os.listdir(dir_path):
            print(f"  - {file}")
    else:
        print(f"Directory not found: {dir_path}")