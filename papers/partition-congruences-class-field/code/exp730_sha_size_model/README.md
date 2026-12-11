# Experiment 730: a size-only model for Sha divisibility in quadratic twists

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp730_sha_size_model
python3 model730.py 37a ../exp729_twist_tamagawa_class/out729_37a.txt >  out730.txt
python3 model730.py 66a ../exp729_twist_tamagawa_class/out729_66a.txt >> out730.txt
python3 grade730.py > grade730.txt        # seconds
```
