# Fault Injection Environments

Fault injection is carried out in what we call a fault injection environment. This environment carries out some basic operations to generate "faulty strands" and also contains other classes that aid in generating strand distributions and injecting errors which are covered in the next two sections. The environment is represented by a class named ```Fi_env```, and can be found in the file [fi_env.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/fi_env.py). This class is likely not that interesting to the average user as there is little customization that needs to be done here. The only thing that the user should be aware of is the keyword arguments that control the environment, they are listed as:

1. ```fault_model```: name of the fault model that will be used.
2. ```distribution```: name of the distribution that will be used to generate DNA copies.
3. ```reverse_complement```: indicates whether reverse complements should be mixed in when performing fault injection.

The names of valid fault injection models can be found in the ```open``` ```@classmethod``` of the ```BaseFI``` class in [fault_injector.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/fault_injector.py). The same can be found for read distributions in the ```ReadDistribution``` class in the file [readdist.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/readdist.py).

## Fault Injection Models

## Strand Distribution Models

# Configuring Fault Injection Runs

## Fault Injection JSON Config Files


# Collecting Data