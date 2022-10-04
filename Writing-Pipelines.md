# Writing Pipelines

## Pipeline Function

To leverage this infrastructure for large scale experiments, we will go step by step in how to write pipelines and their components so that custom pipeline can be instantiated and experimented with. First, we begin with an example of a very simple pipeline in the following code block to explain the high level anatomy of a typical pipeline. In this code block, we create a pipeline with 4 pipeline components. Namely, and outer Reed Solomon encoder, a Hedges inner encoder, and 2 DNA passes that prepend and append DNA fragments to the final encoded DNA strand. Every pipeline should have the same function signature, where the first argument ``pf`` refers to an object that feeds file data to the pipeline, and ``kwargs`` are the input parameters to the pipeline. The ``kwargs`` parameters can be anything that you want them to be to instantiate your components, though there are some common parameters that are always going to be necessary. They are listed as:

1. ``blockSizeInBytes``:  This sets the number of bytes that a packet will be.
2. ``strandSizeInBytes``: This sets the initial length of the Byte Strand, final length may be longer depending on different encodings. This can be interpreted as the number of file bytes that will be on a single Byte Strand.
3. ``barcode``: This is a tuple of integers (each should be >=0 and <256) that represent the total barcode of each strand in the pipeline.
4. ``upper_strand_length``: This is a value that helps debug pipelines. It sets the upper limit a strand should be, in base pairs. It allows for designs to be known if they yield too long of DNA strands.

Besides these 4 parameters, it is up to the pipeline writer to include additional parameters needed for other components. Once the component objects are instantiated, they must be passed to the ``PipeLine`` constructor as a tuple, and must be in the correct order as they would exist in the pipeline, e.g. recall that the outer encoding should occur before the inner encoding passes. All remaining parameters for the ``PipeLine`` object should generally remain the same. Finally, this ``PipeLine`` object is returned and this concludes the majority of the work needed to get a pipeline that will encode and decode information between digital and DNA form. Note, required python modules will be necessary as related to each component that is used in the pipeline, the imports in this example should cover the exampled components.

```python
#imports necessary for the example
from dnastorage.codec import PipeLine as pipeline
from dnastorage.codec.hedges import *
from dnastorage.codec.phys import *
from dnastorage.codec.block import *

BasicPipeline(pf,**kwargs):

   #basic pipeline parameters, should be a part of every pipeline
   blockSizeInBytes=kwargs.get("blockSizeInBytes",150*15)
   strandSizeInBytes=kwargs.get("strandSizeInBytes",15)
   barcode = kwargs.get("barcode",tuple())
   upper_strand_length = kwargs.get("upper_strand_length",2000)

   #parameters with specific components
   primer5 = kwargs.get("primer5","")
   primer3 = kwargs.get("primer3","")
   outerECCStrands = kwargs.get("outerECCStrands",50)
   outerECCDivisor = kwargs.get("outerECCDivisor",50)

   #instantiate components
   p5 = PrependSequencePipeline(primer5,handler="align",search_range=20)
   p3 = AppendSequencePipeline(reverse_complement(primer3),handler="align",search_range=20)
   consolidator = SimpleMajorityVote()
   hedges = FastHedgesPipeline()
   rsOuter = ReedSolomonOuterPipeline(outerECCDivisor,outerECCStrands)
   #put components together and return the PipeLine object
   return pipeline.PipeLine((rsOuter,hedges,p5,p3),consolidator,blockSizeInBytes,strandSizeInBytes,upper_strand_length,1,
                      packetizedfile=pf,barcode=barcode)

```

## Registering a New Pipeline Function
The final step in writing a new pipeline before it can be used in experiments is to register it in a datastructure so that it is known to other parts of the infrastructure. This datastructure, which is a dictionary named ```FileSystemFormats```, that can be found in the [formats.py](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/system/formats.py) file. Given the file signature given to our ```BasicPipeline`` from before, we simply need to add an entry to the dictionary as follows. 

```python
FileSystemFormats = {
...
0x0704 : [0x0704,None,None,"BasicPipeline","Simple example of a new pipeline",BasicPipeline,BasicPipeline],
...
}
```

The added fields are as follows:


# How to Write New Components

There are a number of components that are available for immediate use in the [codec directory](https://github.ncsu.edu/dna-based-storage/dnastorage/tree/main/dnastorage/codec) of this project, and there are a number of pipelines that can be immediately used in the [builder.py file](https://github.ncsu.edu/dna-based-storage/dnastorage/blob/main/dnastorage/arch/builder.py), but to further extend this infrastructure for your own needs you will likely need to write your own components. The following sections will go over the required inheritance and signatures for a working pipeline component that can then be imported to your pipeline function.

## Class Inheritance and Required Methods

1. Binary to Binary
2. Binary to DNA
3. DNA to DNA

## Probes 

## DNA Strand Consolidation

