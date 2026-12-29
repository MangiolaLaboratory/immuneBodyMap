# edit_covariates() synchronised from MangiolaLaboratory/immuneBodyMap
# vignettes/R/composition_sccomp_pipeline.R (master branch inline definition)
# Source: https://github.com/MangiolaLaboratory/immuneBodyMap/blob/master/vignettes/R/composition_sccomp_pipeline.R
# Synced: 2026-12-10 17:17 ACDT
# Local adaptation: read the disease grouping table bundled with the repository.
#
edit_covariates <- function(tbl){
    
    tissue_grouped = list(
      
      # Respiratory System
      "respiratory system" = c(
        "lung", "lung parenchyma", "alveolus of lung",  "bronchus",
        "respiratory airway", "pleura", "pleural effusion", "middle lobe of right lung",
        "upper lobe of left lung", "lower lobe of left lung", "upper lobe of right lung",
        "lower lobe of right lung", "lingula of left lung", "right lung", "left lung"
      ),
      
      "trachea" = c( "epithelium of trachea", "trachea"),
      
      # Cardiovascular System
      "cardiovascular system" = c(
        "heart", "heart left ventricle", "heart right ventricle", "cardiac ventricle",
        "cardiac atrium", "right cardiac atrium", "left cardiac atrium", "apex of heart",
        "aorta", "coronary artery", 
        "venous blood", "anterior wall of left ventricle", "myocardium", "interventricular septum", "ventricular tissue", "basal zone of heart"
      ),
      
      "vasculature" = c("kidney blood vessel", "artery", "vein", "vasculature", "mesenteric artery"),
      
      # Umbilical Cord Blood
      "umbilical cord blood" = "umbilical cord blood",
      
      # Oesophagus
      "oesophagus" = c(
        "esophagus", "lower esophagus", "esophagus muscularis mucosa",
        "submucosal esophageal gland",
        
        # Epithelium
        "epithelium of esophagus"
      ),
      
      # Stomach
      "stomach" = c(
        "stomach", "body of stomach", "cardia of stomach"
      ),
      
      # Small Intestine
      "small intestine" = c(
        "small intestine", "duodenum", "jejunum", "ileum",
        
        # Epithelium
        "epithelium of small intestine", "jejunal epithelium", "ileal epithelium",
        "submucosa of ileum", "lamina propria of small intestine"
      ),
      
      # Large Intestine
      "large intestine" = c(
        "large intestine", "colon", "left colon", "right colon",
        "sigmoid colon", "descending colon", "transverse colon",
        "ascending colon", "hepatic flexure of colon", "caecum",
        "rectum", "appendix", "vermiform appendix",
        
        # epithelium
        "colonic epithelium", "submucosa of ascending colon", "lamina propria of large intestine",
        "mucosa of colon", "lamina propria of mucosa of colon", "caecum epithelium"
      ),
      
      # Digestive System (General)
      "digestive system (general)" = c(
        "intestine", "hindgut", "lamina propria", "mucosa"
      ),
      
      # Nasal, Oral, and Pharyngeal Regions
      "nasal, oral, and pharyngeal regions" = c(
        "nasal cavity", "nasopharynx", "oral mucosa", "tongue", "anterior part of tongue",
        "posterior part of tongue", "gingiva", "nose", "saliva"
      ),
      
      # Cerebral Lobes and Cortical Areas
      "cerebral lobes and cortical areas" = c(
        "frontal lobe", "left frontal lobe", "right frontal lobe", "primary motor cortex",
        "dorsolateral prefrontal cortex", "superior frontal gyrus", "orbitofrontal cortex",
        "medial orbital frontal cortex", "Broca's area", "prefrontal cortex",
        "temporal lobe", "left temporal lobe", "right temporal lobe", 
        "angular gyrus", "entorhinal cortex",
        "parietal lobe", "left parietal lobe", "right parietal lobe", "primary somatosensory cortex",
        "occipital lobe", "right occipital lobe", "primary visual cortex",
        "occipital cortex", "insular cortex", "parietal cortex", "temporal cortex",
        "frontal cortex", "Brodmann (1909) area 4", "temporoparietal junction",
        "middle temporal gyrus", "cingulate cortex", "brain", "brain white matter", "cerebral cortex", "cerebral nuclei"
      ),
      
      # Limbic and Basal Systems
      "limbic and basal systems" = c(
        "anterior cingulate cortex", "anterior cingulate gyrus", "hippocampal formation",
        "hypothalamus", "thalamic complex", "dentate nucleus", "basal ganglion",
        "caudate nucleus", "putamen", "substantia nigra pars compacta",
        "lateral ganglionic eminence", "medial ganglionic eminence",
        "caudal ganglionic eminence", "ganglionic eminence"
      ),
      
      # Brainstem and Cerebellar Structures
      "brainstem and cerebellar structures" = c(
        "pons", "midbrain", "myelencephalon", "telencephalon", "forebrain",
        "cerebellum", "cerebellum vermis lobule", "cerebellar cortex",
        "hemisphere part of cerebellar posterior lobe", "white matter of cerebellum"
      ),
      
      # General Brain and Major Structures
      "general brain and major structures" = c(
        "spinal cord", "neural tube", "cervical spinal cord white matter"
      ),
      
      # Muscular System (Skeletal Muscles)
      "muscular system (skeletal muscles)" = c(
        "rectus abdominis muscle", "gastrocnemius", "muscle of abdomen", "muscle organ",
        "muscle tissue", "pelvic diaphragm muscle", "skeletal muscle tissue", "muscle of pelvic diaphragm"
      ),
      
      # Connective Tissue
      "connective tissue" = c(
        "connective tissue", "tendon of semitendinosus", "vault of skull", "bone spine",
        "rib"
      ),
      
      # Adipose Tissue
      "adipose tissue" = c(
        "adipose tissue", "subcutaneous adipose tissue", "visceral abdominal adipose tissue",
        "perirenal fat", "omental fat pad", "subcutaneous abdominal adipose tissue",
        "abdominal adipose tissue"
      ),
      
      # Endocrine System
      "endocrine system" = c(
        "thyroid gland", "adrenal tissue", "adrenal gland", "islet of Langerhans",
        "endocrine pancreas", "pineal gland"
      ),
      
      # Lymphatic System
      "lymphatic system" = c(
        "lymph node", "mesenteric lymph node", "thoracic lymph node",
        "cervical lymph node", "bronchopulmonary lymph node", "tonsil", "inguinal lymph node"
      ),
      
      # Integumentary System (Skin)
      "integumentary system (skin)" = c(
        "skin of abdomen", "skin of forearm", "skin of scalp", "skin of face", "skin of leg",
        "skin of chest", "skin of back", "skin of hip", "skin of body", "skin of cheek",
        "skin of temple", "skin of shoulder", "skin of external ear", "skin of trunk",
        "skin of prepuce of penis", "skin epidermis", "arm skin", "lower leg skin",
        "hindlimb skin", "zone of skin", "dermis", "skin of nose", "skin of forehead",
        "skin of pes", "axilla"
      ),
      
      # Gastrointestinal Accessory Organs
      "gallbladder" =  "gallbladder",
      
      # Gastrointestinal Accessory Organs
      "pancreas" = c( "pancreas", "exocrine pancreas" ),
      
      # Gastrointestinal Accessory Organs
      "liver" = c( "liver", "caudate lobe of liver", "hepatic cecum" ),
      
      # Spleen
      "spleen" = "spleen",
      
      # Thymus
      "thymus" = "thymus",
      
      # Blood
      "blood" = "blood",
      
      # Bone Marrow
      "bone marrow" = "bone marrow",
      
      # Female Reproductive System
      "female reproductive system" = c(
        "uterus", "myometrium", "fallopian tube", "ampulla of uterine tube",
        "fimbria of uterine tube", "uterine cervix", "endometrium",
        "decidua", "decidua basalis", "placenta", "yolk sac", "isthmus of fallopian tube"
      ),
      "ovary" = "ovary", 
      
      # Male Reproductive System
      "male reproductive system (other)" = c(
        "testis", "gonad"
      ),
      
      # Prostate
      "prostate" = c(
        "prostate gland", "transition zone of prostate", "peripheral zone of prostate"
      ),
      
      # Renal System
      "renal system" = c(
        "kidney", "cortex of kidney", "renal medulla", "renal papilla",
        "renal pelvis", "ureter", "bladder organ"
      ),
      
      # Miscellaneous Glands
      "miscellaneous glands" = c(
        "parotid gland", "lacrimal gland", "sublingual gland", "mammary gland",
        "chorionic villus"
      ),
      
      # Eye and Visual-Related Structures
      "sensory-related structures" = c(
        "retina",
        "retinal neural layer",
        "macula lutea",
        "macula lutea proper",
        "sclera",
        "trabecular meshwork",
        "conjunctiva",
        "pigment epithelium of eye",
        "cornea",
        "iris",
        "ciliary body",
        "peripheral region of retina",
        "eye trabecular meshwork",
        "perifoveal part of retina",
        "choroid plexus",
        "lens of camera-type eye",
        "corneo-scleral junction",
        "fovea centralis",
        "eye",
        "inner ear",
        "vestibular system",
        "primary auditory cortex"
      ),
      
      # Digestive Tract Junctions and Connections
      "digestive tract junctions and connections" = c(
        "esophagogastric junction", "duodeno-jejunal junction", "hepatopancreatic ampulla",
        "hepatopancreatic duct", "pyloric antrum"
      ),
      
      # Peritoneal and Abdominal Cavity Structures
      "peritoneal and abdominal cavity structures" = c(
        "peritoneum", "omentum", "retroperitoneum", "mesentery"
      ),
      
      # Breast
      "breast" = c(
        "breast", "upper outer quadrant of breast"
      )
    )
    
    # Add HCA2025
    
    # Respiratory system
    tissue_grouped[["respiratory system"]] <- unique(c(
      tissue_grouped[["respiratory system"]],
      "epithelium of main bronchus",
      "alveolar sac",
      "terminal bronchus",
      "segmental bronchus",
      "lung epithelium",
      "epithelial lining fluid",
      "bronchial mucosa"
    ))
    
    # Trachea
    tissue_grouped[["trachea"]] <- unique(c(
      tissue_grouped[["trachea"]],
      "carina of trachea"
    ))
    
    # Cardiovascular system
    tissue_grouped[["cardiovascular system"]] <- unique(c(
      tissue_grouped[["cardiovascular system"]],
      "right coronary artery",
      "ascending aorta",
      "descending aorta",
      "bulb of aorta",
      "arch of aorta",
      "abdominal aorta",
      "right atrium auricular region",
      "left atrium auricular region",
      "apical region of left ventricle"
    ))
    
    # Vasculature
    tissue_grouped[["vasculature"]] <- unique(c(
      tissue_grouped[["vasculature"]],
      "iliac artery",
      "pulmonary artery",
      "femoral artery",
      "carotid artery segment"
    ))
    
    # Oesophagus
    tissue_grouped[["oesophagus"]] <- unique(c(
      tissue_grouped[["oesophagus"]],
      "esophagus muscularis mucosa"
    ))
    
    # Stomach
    tissue_grouped[["stomach"]] <- unique(c(
      tissue_grouped[["stomach"]],
      "epithelium of stomach",
      "pylorus"
    ))
    
    # Small intestine
    tissue_grouped[["small intestine"]] <- unique(c(
      tissue_grouped[["small intestine"]],
      "ileum lamina propria",
      "jejunum lamina propria",
      "duodenal epithelium"
    ))
    
    # Large intestine
    tissue_grouped[["large intestine"]] <- unique(c(
      tissue_grouped[["large intestine"]],
      "mucosa of sigmoid colon",
      "colorectum",
      "colonic mucosa",
      "cecum mucosa",
      "mucosa of transverse colon",
      "rectosigmoid junction"
    ))
    
    # Digestive system
    tissue_grouped[["digestive system (general)"]] <- unique(c(
      tissue_grouped[["digestive system (general)"]],
      "intestinal mucosa"
    ))
    
    # Nasal, oral and pharyngeal
    tissue_grouped[["nasal, oral, and pharyngeal regions"]] <- unique(c(
      tissue_grouped[["nasal, oral, and pharyngeal regions"]],
      "oropharynx",
      "nasal cavity epithelium",
      "oral cavity",
      "dental pulp"
    ))
    
    # Cerebral lobes / cortex
    tissue_grouped[["cerebral lobes and cortical areas"]] <- unique(c(
      tissue_grouped[["cerebral lobes and cortical areas"]],
      "cortex",
      "neocortex",
      "cortical plate",
      "lower layers of the cortex",
      "upper layers of the cortex",
      "lobe of cerebral hemisphere",
      "Brodmann (1909) area 9",
      "Brodmann (1909) area 10",
      "Brodmann (1909) area 7",
      "Brodmann (1909) area 46",
      "Brodmann (1909) area 17",
      "white matter of temporal lobe",
      "white matter of occipital lobe",
      "white matter of parietal lobe",
      "white matter of frontal lobe",
      "visual cortex"
    ))
    
    # Limbic and basal systems
    tissue_grouped[["limbic and basal systems"]] <- unique(c(
      tissue_grouped[["limbic and basal systems"]],
      "medial globus pallidus",
      "nucleus accumbens",
      "ventral part of telencephalon",
      "dorsal plus ventral thalamus",
      "cerebral subcortex",
      "diencephalon",
      "basal forebrain",
      "arcuate nucleus of hypothalamus",
      "amygdala",
      "striatum",
      "caudate-putamen"
    ))
    
    # Brainstem / cerebellar structures
    tissue_grouped[["brainstem and cerebellar structures"]] <- unique(c(
      tissue_grouped[["brainstem and cerebellar structures"]],
      "metencephalon",
      "hindbrain",
      "dorsal motor nucleus of vagus nerve",
      "cerebellar peduncular complex",
      "midbrain tectum",
      "medulla oblongata",
      "midbrain tegmentum"
    ))
    
    # General brain and major structures
    tissue_grouped[["general brain and major structures"]] <- unique(c(
      tissue_grouped[["general brain and major structures"]],
      "brain meninx",
      "forebrain meninges",
      "meninx",
      "cerebrospinal fluid"
    ))
    
    # Muscular system
    tissue_grouped[["muscular system (skeletal muscles)"]] <- unique(c(
      tissue_grouped[["muscular system (skeletal muscles)"]],
      "intercostal muscle",
      "skeletal muscle organ, vertebrate",
      "diaphragm"
    ))
    
    # Connective tissue
    tissue_grouped[["connective tissue"]] <- unique(c(
      tissue_grouped[["connective tissue"]],
      "calcaneal tendon",
      "tendon of quadriceps femoris"
    ))
    
    # Adipose
    tissue_grouped[["adipose tissue"]] <- unique(c(
      tissue_grouped[["adipose tissue"]],
      "visceral fat"
    ))
    
    # Lymphatic system
    tissue_grouped[["lymphatic system"]] <- unique(c(
      tissue_grouped[["lymphatic system"]],
      "external iliac lymph node",
      "cystic lymph node"
    ))
    
    # Skin
    tissue_grouped[["integumentary system (skin)"]] <- unique(c(
      tissue_grouped[["integumentary system (skin)"]],
      "skin of neck",
      "skin of knee",
      "nose skin",
      "scalp",
      "skin of calf"
    ))
    
    # Liver
    tissue_grouped[["liver"]] <- unique(c(
      tissue_grouped[["liver"]],
      "intrahepatic bile duct",
      "left lobe of liver",
      "right lobe of liver"
    ))
    
    # Gallbladder / biliary system
    tissue_grouped[["gallbladder"]] <- unique(c(
      tissue_grouped[["gallbladder"]],
      "biliary system"
    ))
    
    # Female reproductive system
    tissue_grouped[["female reproductive system"]] <- unique(c(
      tissue_grouped[["female reproductive system"]],
      "fimbria of fallopian tube",
      "trophoblast",
      "adnexa of uterus",
      "ampulla of fallopian tube"
    ))
    
    # Ovary
    tissue_grouped[["ovary"]] <- unique(c(
      tissue_grouped[["ovary"]],
      "left ovary",
      "right ovary"
    ))
    
    # Renal / urinary system
    tissue_grouped[["renal system"]] <- unique(c(
      tissue_grouped[["renal system"]],
      "urinary bladder"
    ))
    
    # Miscellaneous glands
    tissue_grouped[["miscellaneous glands"]] <- unique(c(
      tissue_grouped[["miscellaneous glands"]],
      "labial gland",
      "submandibular gland",
      "salivary gland epithelium"
    ))
    
    # Sensory / ocular structures
    tissue_grouped[["sensory-related structures"]] <- unique(c(
      tissue_grouped[["sensory-related structures"]],
      "optic choroid",
      "corneal epithelium",
      "corneal endothelium",
      "chorioretinal region",
      "substantia propria of cornea",
      "uvea",
      "choroid plexus epithelium",
      "cranial nerve II",
      "ocular surface region",
      "pigmented layer of retina",
      "tunica fibrosa of eyeball",
      "eyeball of camera-type eye",
      "optic disc",
      "central retina",
      "dorsal root ganglion"
    ))
    
    # Digestive tract junctions / connections
    tissue_grouped[["digestive tract junctions and connections"]] <- unique(c(
      tissue_grouped[["digestive tract junctions and connections"]],
      "common bile duct"
    ))
    
    # Peritoneal / abdominal cavity
    tissue_grouped[["peritoneal and abdominal cavity structures"]] <- unique(c(
      tissue_grouped[["peritoneal and abdominal cavity structures"]],
      "paracolic gutter",
      "parietal peritoneum",
      "ascitic fluid"
    ))
    
    # Breast
    tissue_grouped[["breast"]] <- unique(c(
      tissue_grouped[["breast"]],
      "mammary gland connective tissue",
      "parenchyma of mammary gland",
      "milk"
    ))
    
    # Reshape
    tissue_grouped = 
      tissue_grouped |> 
      enframe(name ="tissue_groups") |> 
      distinct() |> 
      unnest(value) |> 
      rename(tissue = value) 
    
    ethnicity_grouped <- tribble(
      ~self_reported_ethnicity, ~ethnicity_groups,
      "unknown", "Other/Unknown",
      "European", "European",
      "Korean", "East Asian",
      "Asian", "East Asian",
      "Japanese", "Japanese",
      "African American", "African",
      "Hispanic or Latin American", "Hispanic/Latin American",
      "Hispanic or Latin", "Hispanic/Latin American",
      "Singaporean Chinese", "East Asian",
      "Han Chinese", "East Asian",
      "Singaporean Indian", "South Asian",
      "Singaporean Malay", "Other/Unknown",
      "British", "European",
      "African", "African",
      "South Asian", "South Asian",
      "European American", "European",
      "East Asian", "East Asian",
      "American", "Other/Unknown",
      "African American or Afro-Caribbean", "African",
      "Oceanian", "Native American & Pacific Islander",
      "Jewish Israeli", "Middle Eastern & North African",
      "Chinese", "East Asian",
      "South East Asian", "Other/Unknown",
      "Greater Middle Eastern  (Middle Eastern or North African or Persian)", "Middle Eastern & North African",
      "Native American", "Native American & Pacific Islander",
      "Pacific Islander", "Native American & Pacific Islander",
      "Finnish", "European",
      "Bangladeshi", "South Asian",
      "Native American,Hispanic or Latin American", "Hispanic/Latin American",
      "Irish", "European",
      "Iraqi", "Middle Eastern & North African",
      "European,Asian", "European"
    )
    
    ethnicity_grouped <- bind_rows(
      ethnicity_grouped,
      tribble(
        ~self_reported_ethnicity, ~ethnicity_groups,
        "Australian", "Other/Unknown",
        "Canadian", "Other/Unknown",
        "Thai", "East Asian",
        "European American || Asian", "European",
        "Ethiopian", "African",
        "Arab", "Middle Eastern & North African",
        "Southeast Asian", "East Asian",
        "Indian", "South Asian",
        "Brazilian", "Hispanic/Latin American",
        "Hispanic or Latin || Native American", "Hispanic/Latin American",
        "European American || Hispanic or Latin", "Hispanic/Latin American",
        "African American || European American || Native American", "Other/Unknown",
        "German", "European",
        "Middle Eastern", "Middle Eastern & North African"
      )
    ) %>%
      distinct(self_reported_ethnicity, .keep_all = TRUE)
    
    assay_data_grouped <- tribble(
      ~assay, ~assay_groups,
      "10x 3' v2", "10x Genomics 3",
      "10x 3' v3", "10x Genomics 3",
      "10x 5' v2", "10x Genomics 5",
      "10x 5' v1", "10x Genomics 5",
      "MARS-seq", "Plate based Technologies",
      "10x 3' transcription profiling", "10x Genomics 3",
      "10x 5' transcription profiling", "10x Genomics 5",
      "Smart-seq2", "Smart seq",
      "microwell-seq", "Microwell Technologies",
      "TruDrop", "TruDrop",
      "Drop-seq", "Drop based Technologies",
      "Seq-Well S3", "Microwell Technologies",
      "GEXSCOPE technology", "Other Technologies",
      "Seq-Well", "Microwell Technologies",
      "sci-RNA-seq", "Other Technologies",
      "10x 3' v1", "10x Genomics 3",
      "BD Rhapsody Whole Transcriptome Analysis", "Other Technologies",
      "BD Rhapsody Targeted mRNA", "Other Technologies",
      "CEL-seq2", "Plate based Technologies",
      "SPLiT-seq", "Other Technologies",
      "STRT-seq", "Plate based Technologies",
      "inDrop", "Drop based Technologies",
      "Smart-seq v4", "Smart seq",
      "ScaleBio single cell RNA sequencing", "Other Technologies"
    )
    
    assay_data_grouped <- bind_rows(
      assay_data_grouped,
      tribble(
        ~assay, ~assay_groups,
        "mCT-seq", "Other Technologies",
        "10x multiome", "10x Genomics 3",
        "SORT-seq", "Plate based Technologies",
        "Parse Evercode Whole Transcriptome v2", "Other Technologies",
        "particle-templated instant partition sequencing", "Drop based Technologies",
        "Quartz-seq", "Plate based Technologies",
        "CEL-seq", "Plate based Technologies",
        "Asteria scRNA-seq kit", "Other Technologies",
        "HIVE CLX Single-Cell RNAseq Solution", "Microwell Technologies",
        "10x gene expression flex", "10x Genomics 3",
        "modified STRT-seq", "Plate based Technologies",
        "Smart-seq", "Smart seq",
        "sci-RNA-seq3", "Other Technologies"
      )
    ) %>%
      distinct(assay, .keep_all = TRUE)
    
    disease_data_grouped <- tribble(
      ~disease, ~disease_groups,
      
      # Normal control
      "normal", "Normal",
      
      # Isolated Diseases
      "COVID-19", "COVID-19 related",
      "post-COVID-19 disorder", "COVID-19 related",
      "long COVID-19", "COVID-19 related",
      "glioblastoma", "Glioblastoma",
      "lung adenocarcinoma", "Lung Adenocarcinoma",
      "systemic lupus erythematosus", "Systemic Lupus Erythematosus",
      
      # Infectious and Immune-related Diseases (other than COVID-19)
      "Crohn disease", "Infectious and Immune-related Diseases",
      "Crohn ileitis", "Infectious and Immune-related Diseases",
      "pneumonia", "Infectious and Immune-related Diseases",
      "common variable immunodeficiency", "Infectious and Immune-related Diseases",
      "toxoplasmosis", "Infectious and Immune-related Diseases",
      "Plasmodium malariae malaria", "Infectious and Immune-related Diseases",
      "type 1 diabetes mellitus", "Infectious and Immune-related Diseases",
      "influenza", "Infectious and Immune-related Diseases",
      "chronic rhinitis", "Infectious and Immune-related Diseases",
      "periodontitis", "Infectious and Immune-related Diseases",
      "localized scleroderma", "Infectious and Immune-related Diseases",
      "lymphangioleiomyomatosis", "Infectious and Immune-related Diseases",
      "listeriosis", "Infectious and Immune-related Diseases",
      
      # Cancer (other than isolated cancers)
      "squamous cell lung carcinoma", "Cancer",
      "small cell lung carcinoma", "Cancer",
      "non-small cell lung carcinoma", "Cancer",
      "breast carcinoma", "Cancer",
      "breast cancer", "Cancer",
      "luminal B breast carcinoma", "Cancer",
      "luminal A breast carcinoma", "Cancer",
      "triple-negative breast carcinoma", "Cancer",
      "gastric cancer", "Cancer",
      "colorectal cancer", "Cancer",
      "colon sessile serrated adenoma/polyp", "Cancer",
      "follicular lymphoma", "Cancer",
      "B-cell acute lymphoblastic leukemia", "Cancer",
      "B-cell non-Hodgkin lymphoma", "Cancer",
      "acute myeloid leukemia", "Cancer",
      "acute promyelocytic leukemia", "Cancer",
      "plasma cell myeloma", "Cancer",
      "clear cell renal carcinoma", "Cancer",
      "nonpapillary renal cell carcinoma", "Cancer",
      "basal cell carcinoma", "Cancer",
      "colorectal neoplasm", "Cancer",
      "adenocarcinoma", "Cancer",
      "chromophobe renal cell carcinoma", "Cancer",
      "neuroendocrine carcinoma", "Cancer",
      "lung large cell carcinoma", "Cancer",
      "tongue cancer", "Cancer",
      "Wilms tumor", "Cancer",
      "pleomorphic carcinoma", "Cancer",
      "blastoma", "Cancer",
      
      # Neurodegenerative and Neurological Disorders
      "dementia", "Neurodegenerative and Neurological Disorders",
      "Alzheimer disease", "Neurodegenerative and Neurological Disorders",
      "Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "amyotrophic lateral sclerosis", "Neurodegenerative and Neurological Disorders",
      "multiple sclerosis", "Neurodegenerative and Neurological Disorders",
      "Down syndrome", "Neurodegenerative and Neurological Disorders",
      "trisomy 18", "Neurodegenerative and Neurological Disorders",
      "frontotemporal dementia", "Neurodegenerative and Neurological Disorders",
      "temporal lobe epilepsy", "Neurodegenerative and Neurological Disorders",
      "Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "amyotrophic lateral sclerosis 26 with or without frontotemporal dementia", "Neurodegenerative and Neurological Disorders",
      
      # Respiratory Conditions
      "pulmonary fibrosis", "Respiratory Conditions",
      "respiratory system disorder", "Respiratory Conditions",
      "chronic obstructive pulmonary disease", "Respiratory Conditions",
      "cystic fibrosis", "Respiratory Conditions",
      "interstitial lung disease", "Respiratory Conditions",
      "hypersensitivity pneumonitis", "Respiratory Conditions",
      "non-specific interstitial pneumonia", "Respiratory Conditions",
      "aspiration pneumonia", "Respiratory Conditions",
      "pulmonary emphysema", "Respiratory Conditions",
      "pulmonary sarcoidosis", "Respiratory Conditions",
      
      # Cardiovascular Diseases
      "myocardial infarction", "Cardiovascular Diseases",
      "acute myocardial infarction", "Cardiovascular Diseases",
      "dilated cardiomyopathy", "Cardiovascular Diseases",
      "heart failure", "Cardiovascular Diseases",
      "arrhythmogenic right ventricular cardiomyopathy", "Cardiovascular Diseases",
      "congenital heart disease", "Cardiovascular Diseases",
      "non-compaction cardiomyopathy", "Cardiovascular Diseases",
      "cardiomyopathy", "Cardiovascular Diseases",
      "heart disorder", "Cardiovascular Diseases",
      
      # Metabolic and Other Disorders
      "type 2 diabetes mellitus", "Metabolic and Other Disorders",
      "chronic kidney disease", "Metabolic and Other Disorders",
      "digestive system disorder", "Metabolic and Other Disorders",
      "primary sclerosing cholangitis", "Metabolic and Other Disorders",
      "gastritis", "Metabolic and Other Disorders",
      "acute kidney failure", "Metabolic and Other Disorders",
      "tubular adenoma", "Metabolic and Other Disorders",
      "benign prostatic hyperplasia", "Metabolic and Other Disorders",
      "opiate dependence", "Metabolic and Other Disorders",
      "gingivitis", "Metabolic and Other Disorders",
      "hyperplastic polyp", "Metabolic and Other Disorders",
      "clonal hematopoiesis", "Metabolic and Other Disorders",
      "epilepsy", "Metabolic and Other Disorders",
      "age related macular degeneration 7", "Metabolic and Other Disorders",
      "kidney benign neoplasm", "Metabolic and Other Disorders",
      "malignant pancreatic neoplasm", "Metabolic and Other Disorders",
      "cataract", "Metabolic and Other Disorders",
      "macular degeneration", "Metabolic and Other Disorders",
      "hydrosalpinx", "Metabolic and Other Disorders",
      "tubulovillous adenoma", "Metabolic and Other Disorders",
      "gastric intestinal metaplasia", "Metabolic and Other Disorders",
      "Barrett esophagus", "Metabolic and Other Disorders",
      
      # Other Diseases
      "injury", "Other Diseases",
      "anencephaly", "Other Diseases",
      "primary biliary cholangitis", "Other Diseases",
      "keloid", "Other Diseases",
      "kidney oncocytoma", "Other Diseases",
      "respiratory failure", "Other Diseases",
      "pilocytic astrocytoma", "Other Diseases"
    )
    
    new_disease_data_grouped <- tribble(
      ~disease, ~disease_groups,
      
      "dementia || Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "malignant ovarian serous tumor", "Cancer",
      "leukoencephalopathy, diffuse hereditary, with spheroids 1", "Neurodegenerative and Neurological Disorders",
      "dementia || progressive supranuclear palsy", "Neurodegenerative and Neurological Disorders",
      "Sjogren syndrome", "Infectious and Immune-related Diseases",
      "vascular dementia || Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "schizophrenia || type 1 diabetes mellitus", "Other Diseases",
      "breast mucinous carcinoma", "Cancer",
      "dementia || Alzheimer disease", "Neurodegenerative and Neurological Disorders",
      "dementia || amyotrophic lateral sclerosis", "Neurodegenerative and Neurological Disorders",
      "tauopathy", "Neurodegenerative and Neurological Disorders",
      "oral cavity squamous cell carcinoma", "Cancer",
      "melanoma", "Cancer",
      "dementia || post-traumatic stress disorder", "Neurodegenerative and Neurological Disorders",
      "dementia || schizophrenia || head injury", "Neurodegenerative and Neurological Disorders",
      "bipolar I disorder || brain neoplasm", "Other Diseases",
      "dementia || normal pressure hydrocephalus", "Neurodegenerative and Neurological Disorders",
      "dementia || Parkinson disease || Lewy body dementia || head injury", "Neurodegenerative and Neurological Disorders",
      "atrial fibrillation || mitral valve insufficiency", "Cardiovascular Diseases",
      "open-angle glaucoma", "Metabolic and Other Disorders",
      "prediabetes syndrome", "Metabolic and Other Disorders",
      "dementia || vascular dementia || Alzheimer disease || schizophrenia", "Neurodegenerative and Neurological Disorders",
      "hematologic disorder", "Other Diseases",
      "isolated focal cortical dysplasia type II", "Neurodegenerative and Neurological Disorders",
      "type 1 diabetes mellitus || schizoaffective depressive disorder", "Other Diseases",
      "bipolar I disorder || bulimia nervosa", "Other Diseases",
      "dementia || Alzheimer disease || normal pressure hydrocephalus", "Neurodegenerative and Neurological Disorders",
      "bipolar I disorder || attention deficit-hyperactivity disorder", "Other Diseases",
      "schizophrenia || type 1 diabetes mellitus || tardive dyskinesia", "Other Diseases",
      "bipolar I disorder || atherosclerosis", "Other Diseases",
      "estrogen-receptor positive breast cancer", "Cancer",
      "vascular dementia || progressive supranuclear palsy", "Neurodegenerative and Neurological Disorders",
      "dementia || vascular dementia || diabetes mellitus", "Neurodegenerative and Neurological Disorders",
      "schizophrenia || type 2 diabetes mellitus || tardive dyskinesia", "Other Diseases",
      "major depressive disorder || schizophrenia || atherosclerosis", "Other Diseases",
      "vascular dementia || diabetes mellitus || Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "dementia || major depressive disorder || Alzheimer disease || Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "bipolar I disorder || type 2 diabetes mellitus", "Other Diseases",
      "brain cancer", "Cancer",
      "bipolar I disorder", "Other Diseases",
      "dementia || vascular dementia", "Neurodegenerative and Neurological Disorders",
      "myelodysplastic/myeloproliferative disease", "Cancer",
      "bipolar I disorder || anorexia nervosa || obsessive-compulsive disorder", "Other Diseases",
      "invasive tubular breast carcinoma || invasive lobular breast carcinoma", "Cancer",
      "schizophrenia || brain neoplasm", "Other Diseases",
      "HER2 positive breast carcinoma", "Cancer",
      "bipolar disorder", "Other Diseases",
      "type 1 diabetes mellitus || atherosclerosis", "Other Diseases",
      "type 2 diabetes mellitus || atherosclerosis", "Other Diseases",
      "cytomegalovirus infection", "Infectious and Immune-related Diseases",
      "dementia || Alzheimer disease || Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "myelodysplastic syndrome", "Cancer",
      "cognitive disorder", "Neurodegenerative and Neurological Disorders",
      "dementia || schizophrenia || Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "dementia || frontotemporal dementia", "Neurodegenerative and Neurological Disorders",
      "dementia || Alzheimer disease || brain neoplasm", "Neurodegenerative and Neurological Disorders",
      "dementia || diabetes mellitus || Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "HIV infectious disease || leishmaniasis", "Infectious and Immune-related Diseases",
      "head injury", "Other Diseases",
      "vascular dementia || diabetes mellitus", "Neurodegenerative and Neurological Disorders",
      "juvenile dermatomyositis", "Infectious and Immune-related Diseases",
      "bipolar I disorder || obsessive-compulsive disorder", "Other Diseases",
      "atherosclerosis || tardive dyskinesia || schizoaffective bipolar disorder", "Other Diseases",
      "squamous cell carcinoma", "Cancer",
      "enamel caries", "Other Diseases",
      "brain neoplasm", "Cancer",
      "dementia || vascular dementia || Alzheimer disease || diabetes mellitus", "Neurodegenerative and Neurological Disorders",
      "bipolar I disorder || post-traumatic stress disorder", "Other Diseases",
      "bipolar II disorder || type 2 diabetes mellitus", "Other Diseases",
      "dementia || Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "atherosclerosis", "Cardiovascular Diseases",
      "dementia || vascular dementia || tauopathy", "Neurodegenerative and Neurological Disorders",
      "dementia || multiple sclerosis", "Neurodegenerative and Neurological Disorders",
      "bipolar I disorder || type 1 diabetes mellitus", "Other Diseases",
      "bipolar II disorder || type 1 diabetes mellitus", "Other Diseases",
      "heart valve disorder", "Cardiovascular Diseases",
      "bipolar I disorder || anorexia nervosa", "Other Diseases",
      "lung cancer", "Cancer",
      "myocarditis", "Cardiovascular Diseases",
      "lymphoid interstitial pneumonia", "Respiratory Conditions",
      "dementia || vascular dementia || head injury", "Neurodegenerative and Neurological Disorders",
      "dementia || brain neoplasm", "Neurodegenerative and Neurological Disorders",
      "normal pressure hydrocephalus", "Neurodegenerative and Neurological Disorders",
      "schizophrenia || type 1 diabetes mellitus || atherosclerosis", "Other Diseases",
      "ulcerative colitis", "Infectious and Immune-related Diseases",
      "ovarian cancer", "Cancer",
      "major depressive disorder || tauopathy", "Neurodegenerative and Neurological Disorders",
      "vascular dementia", "Neurodegenerative and Neurological Disorders",
      "oropharynx squamous cell carcinoma", "Cancer",
      "schizoaffective depressive disorder", "Other Diseases",
      "dementia || Alzheimer disease || Parkinson disease || Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "epilepsy || schizophrenia || tardive dyskinesia", "Other Diseases",
      "metastatic melanoma", "Cancer",
      "epilepsy || schizophrenia", "Other Diseases",
      "lymphoma", "Cancer",
      "dementia || Alzheimer disease || diabetes mellitus", "Neurodegenerative and Neurological Disorders",
      "dementia || Alzheimer disease || Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "anthracosis", "Respiratory Conditions",
      "coronary artery disorder", "Cardiovascular Diseases",
      "HIV infectious disease || visceral leishmaniasis", "Infectious and Immune-related Diseases",
      "hypertrophic cardiomyopathy", "Cardiovascular Diseases",
      "primary cutaneous diffuse large B-cell lymphoma, Leg type", "Cancer",
      "dementia || Parkinson disease || progressive supranuclear palsy", "Neurodegenerative and Neurological Disorders",
      "diabetes mellitus", "Metabolic and Other Disorders",
      "neuroblastoma", "Cancer",
      "bipolar I disorder || bulimia nervosa || obsessive-compulsive disorder", "Other Diseases",
      "dementia || tauopathy", "Neurodegenerative and Neurological Disorders",
      "schizophrenia || atherosclerosis", "Other Diseases",
      "intestinal failure–associated liver disease", "Metabolic and Other Disorders",
      "diffuse large B-cell lymphoma", "Cancer",
      "celiac disease", "Infectious and Immune-related Diseases",
      "dementia || Alzheimer disease || amyotrophic lateral sclerosis", "Neurodegenerative and Neurological Disorders",
      "dementia || Alzheimer disease || schizophrenia || Lewy body dementia", "Neurodegenerative and Neurological Disorders",
      "schizophrenia || type 2 diabetes mellitus", "Other Diseases",
      "myocardial ischemia", "Cardiovascular Diseases",
      "colon adenocarcinoma", "Cancer",
      "prostatic acinar adenocarcinoma", "Cancer",
      "inflammatory bowel disease", "Infectious and Immune-related Diseases",
      "dementia || head injury", "Neurodegenerative and Neurological Disorders",
      "bipolar II disorder", "Other Diseases",
      "pulpitis", "Infectious and Immune-related Diseases",
      "dementia || vascular dementia || Alzheimer disease || Parkinson disease", "Neurodegenerative and Neurological Disorders",
      "bipolar disorder || attention deficit-hyperactivity disorder", "Other Diseases",
      "schizophrenia", "Other Diseases",
      "dementia || vascular dementia || schizophrenia", "Neurodegenerative and Neurological Disorders",
      "bronchopulmonary dysplasia", "Respiratory Conditions",
      "dementia || Alzheimer disease || schizophrenia", "Neurodegenerative and Neurological Disorders",
      "progressive supranuclear palsy", "Neurodegenerative and Neurological Disorders",
      "colorectal carcinoma || metastatic malignant neoplasm", "Cancer",
      "rheumatoid arthritis", "Infectious and Immune-related Diseases",
      "liver cancer", "Cancer",
      "diabetes mellitus || schizophrenia", "Other Diseases",
      "inflammatory disease", "Infectious and Immune-related Diseases",
      "dementia || vascular dementia || Alzheimer disease", "Neurodegenerative and Neurological Disorders",
      "dementia || schizophrenia", "Neurodegenerative and Neurological Disorders",
      "dementia || Alzheimer disease || frontotemporal dementia", "Neurodegenerative and Neurological Disorders",
      "diabetes mellitus || head injury", "Other Diseases",
      "dementia || Alzheimer disease || diabetes mellitus || Parkinson disease || head injury",
      "Neurodegenerative and Neurological Disorders",
      "obstructive nephropathy", "Metabolic and Other Disorders",
      "schizophrenia || tardive dyskinesia", "Other Diseases",
      "Pick disease", "Neurodegenerative and Neurological Disorders",
      "uveal melanoma", "Cancer",
      "HIV infectious disease", "Infectious and Immune-related Diseases",
      "bipolar disorder || schizoaffective bipolar disorder", "Other Diseases",
      "bipolar disorder || type 2 diabetes mellitus || schizoaffective bipolar disorder",
      "Other Diseases"
    )
    
    disease_data_grouped <- bind_rows(
      disease_data_grouped,
      tribble(
        ~disease, ~disease_groups,
        "invasive lobular breast carcinoma", "Cancer",
        "invasive ductal breast carcinoma", "Cancer"
      )
    )
    
    # Add only genuinely new disease strings.
    # Existing mappings always win and therefore cannot be overwritten.
    disease_data_grouped <- bind_rows(
      disease_data_grouped,
      new_disease_data_grouped %>%
        anti_join(disease_data_grouped, by = "disease")
    )
    
    disease_csv <- Sys.getenv("DISEASE_GROUPING_CSV")
    if (!nzchar(disease_csv)) {
      repo_root <- Sys.getenv("IMMUNE_HEALTHY_BODY_MAP_ROOT")
      pipeline_root <- Sys.getenv("TAR_PIPELINE_ROOT")
      vignette_dir <- if (nzchar(repo_root)) {
        file.path(repo_root, "vignettes")
      } else if (nzchar(pipeline_root)) {
        dirname(pipeline_root)
      } else if (exists("publication_vignette_root", mode = "function")) {
        publication_vignette_root()
      } else {
        here::here("vignettes")
      }
      disease_csv <- file.path(vignette_dir, "data", "source_tables", "disease_data_grouped_further.csv")
    }
    if (!file.exists(disease_csv)) {
      stop("Missing disease grouping table at ", disease_csv,
           ". Set DISEASE_GROUPING_CSV to the local CSV path.", call. = FALSE)
    }

    disease_data_grouped = 
      disease_data_grouped |> 
      left_join(
        readr::read_csv(disease_csv, show_col_types = FALSE) |>
          rename(disease_groups_further = disease_groups)
      ) |> 
      mutate(disease_groups = if_else(!disease_groups_further |> is.na(), disease_groups_further, disease_groups)) |> 
      select(disease,  disease_groups)
    
    tbl |> 
      
      # TISSUE
      select(-any_of("tissue_groups")) |> 
      left_join(tissue_grouped, copy=TRUE) |> 
      
      # TECH
      left_join(assay_data_grouped, copy=TRUE) |> 
      mutate(assay_groups = if_else(is.na(assay), "Other Technologies", assay_groups)) |> 
      
      # DISEASE
      left_join(disease_data_grouped, copy=TRUE) |> 
      
      # make disease tissue specific, omit Normal
      mutate(disease_groups = paste(disease_groups, tissue_groups, sep = "_")) |> 
      mutate(disease_groups = if_else(disease_groups |> str_detect("Normal_.+"), "Normal", disease_groups))  |> 
      
      
      # TEMPORARY. de-group pancreas and liver
      mutate(tissue_groups = case_when(
        
        tissue %in% c("gallbladder") ~ "gallbladder",
        tissue %in% c("pancreas", "exocrine pancreas") ~ "pancreas",
        tissue %in% c("liver", "caudate lobe of liver", "hepatic cecum" ) ~ "liver",
        TRUE ~ tissue_groups
      )) |> 
      
      # SEX edit
      mutate(sex = if_else(sex |> is.na(), "unknown", sex)) |> 
      
      # Age
      mutate(age_years = age_days / 365) |> 
      mutate(age_bin = dplyr::case_when(
        age_years < 3 ~ "Infancy",
        age_years < 12 ~ "Childhood",
        age_years < 20 ~ "Adolescence",
        age_years < 40 ~ "Young Adulthood",
        age_years < 50 ~ "Middle Age",
        age_years < 60 ~ "Senior_50",
        age_years < 70 ~ "Senior_60",
        age_years >= 70 ~ "Senior_70",
        TRUE ~ NA_character_
      )) |> 
      mutate(age_decade = ceiling(age_years/10) |> as.integer() |> as.character()) |> 
      
      # left_join(age_bin_table, copy=TRUE) |> 
      
      # ETHNICITY
      left_join(ethnicity_grouped, copy=TRUE) |> 
      mutate(ethnicity_groups = if_else(is.na(self_reported_ethnicity), "Other/Unknown", ethnicity_groups)) |> 
      
      dplyr::select(
        cell_id, sample_id, donor_id, dataset_id, title, collection_id, age_days, age_bin, age_decade, sex,
        ethnicity_groups, tissue_groups, tissue, assay_groups, cell_type_unified_ensemble,
        cell_type, disease_groups, is_immune
      ) |>
      
      # Same as scale(age_days, center = 50 * 365), computed in DuckDB, for memory efficiency
      mutate(age_days_centred = age_days - 50 * 365) |>
      mutate(
        age_days_scaled = age_days_centred / sqrt(
          sum(age_days_centred^2, na.rm = TRUE) /
            (sum(as.integer(!is.na(age_days)), na.rm = TRUE) - 1)
        )
      ) |>
      select(-age_days_centred)
    
    
  }     
