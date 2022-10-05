# Fault Injection Environments

Fault injection is carried out in what we call a fault injection environment. This environment carries out some basic operations to generate "faulty strands" and also contains other classes that aid in generating strand distributions and injecting errors which are covered in the next two sections. The environment is represented by a class named ```Fi_env```, and can be found in the file [fi_env.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/fi_env.py). This class is likely not that interesting to the average user as there is little customization that needs to be done here. The only thing that the user should be aware of is the keyword arguments that control the environment, they are listed as:

1. ```fault_model```: name of the fault model that will be used.
2. ```distribution```: name of the distribution that will be used to generate DNA copies.
3. ```reverse_complement```: indicates whether reverse complements should be mixed in when performing fault injection.

The names of valid fault injection models can be found in the ```open``` ```@classmethod``` of the ```BaseFI``` class in [fault_injector.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/fault_injector.py). The same can be found for read distributions in the ```ReadDistribution``` class in the file [readdist.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/readdist.py). With this knowledge you should be able to go directly to the part of the infrastructure that allows you to run fault injection experiments provided you use fault models/distributions that already exist. If that is the case please go to [this section](https://github.ncsu.edu/dna-based-storage/dnastorage/wiki/Fault-Injection#configuring-fault-injection-runs) which explains launching jobs.

## Fault Injection Models

Writing new fault injection models requires extending base classes, similar to what we did for implementing new components. An outline of an extending fault injection model is as follows:

```python
#Need FaultDNA representation
from dnastorage.fi.fault_strand_representation import *
class MyFaultInjector(BaseFI):
    def __init__(self,**args):
        BaseFI.__init__(self)
        #initialize with keyword arguments from args     
    def Run(self):
        out_list = []
        #Fille out_list with FaultDNA objects
        return out_list
```

The job of the fault injector is simple, it uses the attribute ```_input_library``` to generate a list of DNA strands that must be of type ```FaultDNA```. The fault injector can be initialized with anything the user wants to pass in through the keyword arguments in the ```__init__``` method. How the fault injector modifies the ```_input_library``` during the run call is up to the programmer. A ```FaultDNA``` object is instantiated with a reference to a ```BaseDNA``` object, and a string that represents the new DNA strand. The ```FaultDNA``` constructor will ensure all new attributes inserted by probes are added to the object. The ```FaultDNA``` class can be found in the file [fault_strand_representation.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/fi/fault_strand_representation.py) .

## Strand Distribution Models

# Configuring Fault Injection Runs

## Fault Injection JSON Config Files


# Structure of Stored Fault Injection Data