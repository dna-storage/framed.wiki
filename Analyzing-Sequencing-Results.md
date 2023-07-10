Analyzing sequencing data is done in 2 phases. The first phase is a secondary tool to the main fault injection tool, controlled similarly to the fault injection tool, that takes in the sequencing data and runs it through the decode portion of the pipeline. Because sequencing data is unknown, e.g. each strand's origin identity isn't known until performing some form of decoding correctly or aligning to a ground truth set of DNA strands, data cannot be collected initially for sequencing like we collected for fault injection, e.g we can't compare to a baseline strand to determine where errors are occuring. Since we would like to have this kind of in-depth analysis available to sequencing data, the first pass simply needs to generate a mapping between each sequencing read and its index that identifies which encoded strand it has originated from. The second phase utilizes the exact same fault injection setup and code to further analyze the sequencing data so that probes can be used to generate in-depth error analysis. The next sections demonstrate how to configure this first phase of analysis and how to utilize the results in a fault injection run.

# Indexing Sequenced DNA

The script that will be run to generate index maps is [```generate_seq_jobs.py```](../tree/main/tools/lsf/generate_seq_jobs.py). You can run ```python generate_seq_jobs.py --help``` to get more information on the arguments for the script. A lot of the arguments are similar to those for the fault injection script, e.g. describing what queue to submit jobs to, time to run, number of cores, etc. The two most important arguments are:

```--sequencing_path```: A single file or directory of sequencing data to analyze. If it is a directory, all of the files in this directory will be run as an individual job.

```--params```: path to a json file which describes parameters for the decoder used during indexing.

The next section will cover how the ```--params``` json file is specified.

## Sequencing Config Files

Each parameter in the json file can be specified with ```"value_lists"```, etc. just like what was done for fault injection runs. However, there is one main difference between these sequencing configuration files and fault injection configuration files which is the sequencing configuration file supports **multiple** pipeline specifications. The reason to allow for multiple pipelines is because sequencing data may come from an experiment that may pool together multiple files that used separate decoders. Thus, to get the entire set of mapping information out of the sequencing data, it is convenient to run all relevant decoders at the same time. An example of a sequencing configuration file can be found in our [examples](../tree/main/examples/wiki_examples/sequencing) directory, which is also pasted below in the following code block:

```python
{
    "file_list":[
	{
	    "arch": "BasicHedges",
	    "header_version":"0.5",
	    "encoder_params":{
		"primer3": "TTTCCTAAAGGTCGGGGGCA", 
		"primer5": "TCGAAGGCGACAGAAGAGTCAAGGTTC",
		"hedges_rate":0.167,
		"crc_type":"index",
		"strandSizeInBytes": 86,
		"blockSizeInBytes": 86,
		"hedges_guesses":["value_list",200000],
		"outerECCStrands":0,
		"dna_length": 100000, 
		"title": "payload",
		"fi": true,
		"try_reverse":false,
		"reverse_payload":true
	    },
	     "header_params":{
		 "primer3": "AAAAAAAAAAAAAAAAA", 
		 "primer5": "AAAAAAAAAAAAAAAAA", 
		 "hedges_rate": 0.25, 
		 "strandSizeInBytes": 5, 
		 "blockSizeInBytes": 100,
		 "outerECCStrands":36,
		 "dna_length": 400, 
		 "title": "header", 
		 "fi": true
	     },
	    "payload_header_path":"/path/to/payload/header",
	    "header_header_path":"/path/to/header/header"
	}
    ]
}
```
Each sequencing json file must have a ```"file_list"``` entry. This entry must be a list, where each entry in the list will be a dictionary that bundles together parameters for each decoder that is desired to run on the sequencing data. Within each of these entries are entries that are identical to entries in the fault injection generation script, and they do indeed refer to the same things. However, there are 2 entries that are new to the sequencing config file. They are ```"payload_header_path"``` and ```"header_header_path"```. These are paths to the payload header binary files and the header's binary file. The latter is not necessarily required, as it may be attainable from decoding the DNA itself, but may be included to ensure that the header is instantiated properly. These 2 files should have been generated during fault injection runs for the given encoder. For example, from the [section](Fault-Injection#structure-of-stored-fault-injection-data) on fault injection outputs, the file ```header_pipeline<X>.header``` would be used for ```header_header_path``` and ```payload_pipeline<X>.header``` would be used for ```payload_header_path```.

## Indexing Output Data

The organization of data output from sequencing analysis is similar to fault injection, where a unique directory path is generated for sequencing file and total decoder configuration. In each unique path, you will find ```.json``` files that are identical to those output from the fault injection analysis. There are a few new files that are important listed as follows:

1. ```sequencing.stats```: human readable form of data extracted from analyzing the sequencing data.
2. ```sequencing.pickle```: binary pickled form of ```sequencing.stats```.
3. ```sequencing.map```: mapping data output from sequencing in human readable form.
4. ```sequencing.map.pickle```: mapping data in pickled binary form.

The file that is likely immediately interesting to the user is ```sequencing.stats``` which provides a broad overview of how many sequencing strands were imported, how many strands were able to be indexed, and where the strands were filtered out if any. The mapping files, while important, are more of a intermediate data output for doing fault injection analysis.

### Generating a Sequencing Map

A sequencing ```sequencing.map``` is not seomthing FrameD inherently knows how to generate. Thus, a user must include a probe that has support for generating such a file. The most basic method is to check the decoded index of a strand and then write down the index and what fastq ID it pairs with. This is done in the following code, which is included in this code base's set of probes.

```python
class IndexDistribution(BaseCodec,Probe):
    #This probe should be placed after a single strand codec so that analysis can be performed 
    probe_id=0
    def __init__(self,probe_name="",CodecObj=None,prefix_to_match=tuple()):
        BaseCodec.__init__(self,CodecObj)
        if probe_name=="":
            self.name = "index_dist_probe_{}".format(IndexDistribution.probe_id)
        else:
            self.name = probe_name
        #stats collected during encoding, gives baseline
        self._index_dist_probe_key_encode = "{}::index_dist_encode".format(self.name)
        self._total_indexes_encode = "{}::total_indexes_encode".format(self.name)
        #stats collected during decoding, measures reality
        self._index_dist_probe_key_decode = "{}::index_dist_decode".format(self.name)
        self._total_indexes_decode = "{}::total_indexes_decode".format(self.name)
        self._total_indexes_lost = "{}::total_indexes_lost".format(self.name)
        self._total_indexes_lost_barcode_mismatch = "{}::total_indexes_lost_barcode_mismatch".format(self.name)
        self._seq_map = "{}::seq_map".format(self.name)
        stats[self._seq_map]={}
        self._prefix_to_match = prefix_to_match
        self._correct_key="{}::correct_indexes".format(self.name)
        self._incorrect_key="{}::incorrect_indexes".format(self.name)
        self._initial_index_ints_attr = "{}::initial_index_attribute".format(self.name)
        #register sequencing mappings
        self._ideal_index_dist_attr = stats.get_next_name("{}::ideal_decode_dist".format(self.name))
        stats.register_file(self._seq_map,"sequencing.map")
        IndexDistribution.probe_id+=1

    def _encode(self,s):
        stats.inc(self._total_indexes_encode)
        stats.inc(self._index_dist_probe_key_encode,dflt=dict(),coords=s.index_ints)
        setattr(s,self._initial_index_ints_attr,copy.copy(s.index_ints)) #take a snapshot of the indices
        return s

    def _decode(self,s):
        #if hasattr(s,self._initial_index_ints_attr):
        #    stats.inc(self._ideal_index_dist_attr,dflt=dict(),coords=getattr(s,self._initial_index_ints_attr))
        #pipeline doesn't make index_ints until AFTER the whole inner CW to CW cascade runs, do our own translation for now
        try:
            index_ints = tuple(unpack_bytes_to_indexes(s.codewords[0:s.index_bytes],s.index_bit_set))
        except Exception as e:
            stats.inc(self._total_indexes_lost)
            return s
        if self._prefix_to_match != index_ints[:len(self._prefix_to_match)]:
            stats.inc(self._total_indexes_lost_barcode_mismatch)
        else:
            stats.inc(self._total_indexes_decode)
            stats.inc(self._index_dist_probe_key_decode,dflt=dict(),coords=index_ints)
            #if the strand we are seeing is from sequencing, record its index
            if hasattr(s,"record_id"): 
                stats[self._seq_map][s.record_id]=index_ints
            if hasattr(s,self._initial_index_ints_attr):
                if index_ints == tuple(getattr(s,self._initial_index_ints_attr)):
                    stats.inc(self._correct_key)
                else:
                    stats.inc(self._incorrect_key)
        return s


```


# Fault Injection Analysis of Indexed DNA

The main bridge between sequencing analysis and fault injection is the ```sequencing.map.pickle``` file. This is used by a fault injection model that understands this mapping, and uses it to generate "faulty" data from a set of encoded data. Thus, the ```fault_model``` parameter needs to be modified in the fault injection configuration file, and the locations of each sequencing map need to be provided. This is shown in the following example [fault injection script](../tree/main/examples/wiki_examples/fault_injection/basic_hedges_sequencing.json) that is used to analyze sequencing data:

```python
{
    "file":"path/to/file",
    "arch": "BasicHedges",
    "header_version":"0.5",
    "simulation_runs":1000,
    "encoder_params":{
	"primer3": "", 
	"primer5": "",
	"hedges_rate":0.167,
	"crc_type":"index",
	"strandSizeInBytes": 86,
	"blockSizeInBytes": 86,
	"outerECCStrands":["value_list",0],
	"dna_length": 100000, 
	"title": "payload",
	"fi": true,
	"seq":true,
	"try_reverse":false,
	"reverse_payload":true,
	"hedges_guesses":["value_list",100000]
    },
    "header_params":{
	"primer3": "", 
	"primer5": "", 
	"hedges_rate": 0.25, 
	"strandSizeInBytes": 5, 
	"blockSizeInBytes": 100,
	"outerECCStrands":36,
	"dna_length": 400, 
	"title": "header",
	"try_reverse":false,
	"fi": true
    },
    "fault_params":{
	"experiment_path": ["dir_name","/top/sequencing/path",".*\\.fastq/decoder.*/?$"]
    },
    "distribution_params":{
	"mean":["value_list",1],
	"n_success":["value_list",1]
    },
    "fi_env_params":{
	"fault_model":"sequencing_experiment",
	"distribution":"bernoulli",
	"reverse_complement":false
    },
    "dna_processing":{
    }
}
```

In this example, the only fields that needs to be changed is the first and second argument for the ```experiment_path``` entry of ```fault_params```. The first argument should be a path that will act as the root in search for directory names that max the given regular expression. The second argument is a regular expression that that the path name should match. This regular expression is what should be used to target a subset of sequencing data that may match a certain encoder. 

After running a fault injection experiment using sequencing index data, the same exact output files will be generated as discussed previously, and thus data can be compiled and analyzed using dataframes exactly the same as well.

