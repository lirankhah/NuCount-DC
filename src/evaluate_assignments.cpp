#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <iomanip>
#include <algorithm>
#include <cmath>

#ifdef __unix__
#include <sys/stat.h>
#endif

struct ReadMapping {
    std::string genomeFile;
    std::string readName;
    int readLength;
    long referenceIndex;
    int exactMatchCount;
    std::string strand;
    double weight;
    
    std::string getOriginalGenome() const {
     if (readName.find("GCF_000013265.1_ASM1326v1") != std::string::npos) {
            return "GCF_000013265.1_ASM1326v1";
        }
        return "unknown";
    }

    /*
     if (readName.find("GCF_000008865.2_ASM886v2") != std::string::npos) {
            return "GCF_000008865.2_ASM886v2";
        } else if (readName.find("GCF_000013265.1_ASM1326v1") != std::string::npos) {
            return "GCF_000013265.1_ASM1326v1";
        } else if (readName.find("GCF_000987875.1_ASM98787v1") != std::string::npos) {
            return "GCF_000987875.1_ASM98787v1";
        } else if (readName.find("GCF_000017745.1_ASM1774v1") != std::string::npos) {
            return "GCF_000017745.1_ASM1774v1";

        }
        return "unknown";
    */

    std::string getExpectedGenomeFile() const {
        std::string origin = getOriginalGenome();
        if (origin == "unknown") return "unknown";
        return origin;
    }
    
    std::string getShortGenomeName() const {
        std::string name = genomeFile;
        size_t pos = name.find("GCA_");
        if (pos != std::string::npos) {
            size_t end = name.find("_", pos + 4);
            if (end != std::string::npos) {
                return name.substr(pos, end - pos + 10);
            }
        }
        pos = name.find("GCF_");
        if (pos != std::string::npos) {
            size_t end = name.find("_", pos + 4);
            if (end != std::string::npos) {
                return name.substr(pos, end - pos + 10);
            }
        }
        return name.length() > 30 ? name.substr(0, 30) + "..." : name;
    }
};
// Function to load genome lengths from CSV file
std::map<std::string, long> loadGenomeLengthsFromCSV(const std::string& csv_filename)
{
    std::map<std::string, long> genomeLengths;
    std::ifstream csv_file(csv_filename);
    
    if (!csv_file.is_open()) {
        std::cerr << "ERROR: Cannot open CSV file: " << csv_filename << std::endl;
        return genomeLengths;
    }
    
    std::string line;
    
    // Skip the header line
    if (std::getline(csv_file, line)) {
        std::cout << "CSV Header: " << line << std::endl;
    }
    
    // Read each line
    int count = 0;
    while (std::getline(csv_file, line)) {
        std::stringstream ss(line);
        std::string genome_name;
        std::string length_str;
        
        // Read genome name (first column)
        if (std::getline(ss, genome_name, ',')) {
            // Read genome length (second column)
            if (std::getline(ss, length_str, ',')) {
                try {
                    long genome_length = std::stol(length_str);
                    
                    // Remove the .fna extension from genome name if present
                    size_t fna_pos = genome_name.find(".fna");
                    if (fna_pos != std::string::npos) {
                        genome_name = genome_name.substr(0, fna_pos);
                    }
                    
                    // Remove _genomic suffix if present
                    size_t genomic_pos = genome_name.find("_genomic");
                    if (genomic_pos != std::string::npos) {
                        genome_name = genome_name.substr(0, genomic_pos);
                    }
                    
                    genomeLengths[genome_name] = genome_length;
                    count++;
                    
                    std::cout << "Loaded: " << genome_name << " = " << genome_length << " bp" << std::endl;
                    
                } catch (const std::exception& e) {
                    std::cerr << "Warning: Could not parse length for: " << genome_name << std::endl;
                }
            }
        }
    }
    
    csv_file.close();
    std::cout << "\nTotal genomes loaded: " << count << std::endl << std::endl;
    
    return genomeLengths;
}

class MultiSourceAnalyzer {
private:
    std::vector<ReadMapping> mappings;
    std::set<std::string> allGenomes;
    std::map<std::string, std::set<std::string>> readToGenomes;
    std::map<std::string, std::string> genomeToShortName;
    
    std::map<std::string, int> strandCountFWD;
    std::map<std::string, int> strandCountRC;

    /*std::map<std::string, long> genomeLengths = {
        {"GCF_000008865.2_ASM886v2",5594605},
        {"GCF_000013265.1_ASM1326v1",5179971},
        {"GCF_000017745.1_ASM1774v1",5249287},
        {"GCF_000987875.1_ASM98787v1",5153435},
        {"GCF_000026245.1_ASM2624v1",5154862},
        {"GCF_000493755.1_ASM49375v1",5308284},
        {"GCF_000827105.1_ASM82710v1",5104557},
        {"GCF_000988355.1_ASM98835v1",4633461},
        {"GCF_001566655.1_ASM156665v1",5014243},
        {"GCF_001644725.1_ASM164472v1",4989576},
        {"GCF_001900575.1_ASM190057v1",4677457},
        {"GCF_001900675.1_ASM190067v1",5019088},
        {"GCF_002012025.1_ASM201202v1",5395325},
        {"GCF_002056065.1_ASM205606v1",4734219},
        {"GCF_002285755.1_ASM228575v1",5221926},
        {"GCF_003586045.1_E.coli_isolate",5279597},
        {"GCF_003627855.1_ASM362785v1",5300729},
        {"GCF_003999795.1_ASM399979v1",4986450},
        {"GCA_000148605.1_ASM14860v1",5106813},
        {"GCA_005221565.1_ASM522156v1",5517290},
        {"GCF_005954605.1_ASM595460v1",4601511}
    };
    */
    std::string csv_filename = "all_reference_genome_lengths.csv";
    std::map<std::string, long> genomeLengths = loadGenomeLengthsFromCSV(csv_filename);
    
    
   //***************************
    std::map<std::string, std::string> groundTruthMap = {
          {"GCF_000013265.1_ASM1326v1", "GCF_000013265.1_ASM1326v1"}
    };
    /*
       {"GCF_000008865.2_ASM886v2", "GCF_000008865.2_ASM886v2"},
       {"GCF_000013265.1_ASM1326v1", "GCF_000013265.1_ASM1326v1"},
       {"GCF_000987875.1_ASM98787v1", "GCF_000987875.1_ASM98787v1"},
       {"GCF_000017745.1_ASM1774v1", "GCF_000017745.1_ASM1774v1"}
       */

    std::map<std::string, double> totalWeightBySource;
    std::map<std::string, double> correctWeightBySource;
    std::map<std::string, double> incorrectWeightBySource;
    std::map<std::string, double> weightToGenome;
    std::map<std::string, double> correctWeightToGenome;
    std::map<std::pair<std::string, std::string>, double> weightFromSourceToGenome;
    std::map<std::string, double> weightedBasesToGenome;
    
    int totalWeightOneReads;
    std::map<std::string, int> weightOneReadsToGenome;
    std::set<std::string> distinctReads;
    std::map<std::string, double> normalizedWeightToGenome;
    std::map<std::string, int> readCountToGenome;
    std::map<std::string, int> correctReadCountToGenome;
    std::map<std::string, int> incorrectReadCountToGenome;
    std::map<std::string, double> correctWeightToGenomeActual;
    std::map<std::string, double> incorrectWeightToGenomeActual;
    std::map<std::string, std::set<std::string>> missedReadsPerGenome;
    
    std::map<std::string, int> TP_perGenome;
    std::map<std::string, int> FP_perGenome;
    std::map<std::string, int> FN_perGenome;
    std::map<std::string, double> Precision_perGenome;
    std::map<std::string, double> Recall_perGenome;
    std::map<std::string, double> F1_perGenome;
    
    bool isCorrectGenomeForRead(const ReadMapping& mapping) const {
        std::string expectedGenome = mapping.getExpectedGenomeFile();
        if (expectedGenome == "unknown") return false;
        return mapping.genomeFile.find(expectedGenome) != std::string::npos;
    }
    
    long getGenomeLength(const std::string& genomeFile) const {
        for (const auto& gl : genomeLengths) {
            if (genomeFile.find(gl.first) != std::string::npos) {
                return gl.second;
            }
        }
        return 2000000;
    }

public:
    void loadData(const std::string& filename) {
        std::ifstream file(filename);
        if (!file.is_open()) {
            throw std::runtime_error("Cannot open file: " + filename);
        }
        
        std::string line;
        std::getline(file, line);
        if (line.find("GenomeFile") == std::string::npos) {
            processDataLine(line);
        }
        
        while (std::getline(file, line)) {
            if (line.empty()) continue;
            processDataLine(line);
        }
        file.close();
        
        for (const auto& genome : allGenomes) {
            ReadMapping temp;
            temp.genomeFile = genome;
            genomeToShortName[genome] = temp.getShortGenomeName();
        }
        
        computeWeightedMetrics();
        computeNewMetrics();
        debugDataAnalysis();
    }
    
    void processDataLine(const std::string& line) {
        std::istringstream ss(line);
        std::string item;
        ReadMapping mapping;
        
        std::getline(ss, mapping.genomeFile, ',');
        std::getline(ss, mapping.readName, ',');
        std::getline(ss, item, ',');
        mapping.readLength = std::stoi(item);
        std::getline(ss, item, ',');
        mapping.referenceIndex = std::stol(item);
        std::getline(ss, item, ',');
        mapping.exactMatchCount = std::stoi(item);
        std::getline(ss, mapping.strand, ',');
        std::getline(ss, item, ',');
        mapping.weight = std::stod(item);
        
        mappings.push_back(mapping);
        allGenomes.insert(mapping.genomeFile);
        readToGenomes[mapping.readName].insert(mapping.genomeFile);
        distinctReads.insert(mapping.readName);

        if (mapping.strand == "FWD") {
            strandCountFWD[mapping.genomeFile]++;
        } else if (mapping.strand == "RC") {
            strandCountRC[mapping.genomeFile]++;
        }
    }
    
    void computeWeightedMetrics() {
        for (const auto& m : mappings) {
            std::string src = m.getOriginalGenome();
            if (src == "unknown") continue;
            
            totalWeightBySource[src] += m.weight;
            weightToGenome[m.genomeFile] += m.weight;
            weightFromSourceToGenome[{src, m.genomeFile}] += m.weight;
            weightedBasesToGenome[m.genomeFile] += (m.readLength * m.weight);
            
            bool isCorrect = isCorrectGenomeForRead(m);
            if (isCorrect) {
                correctWeightBySource[src] += m.weight;
                correctWeightToGenome[m.genomeFile] += m.weight;
            } else {
                incorrectWeightBySource[src] += m.weight;
            }
        }
    }
    
    void computeNewMetrics() {
        totalWeightOneReads = 0;
        
        std::map<std::string, std::set<std::string>> genomesPerRead;
        std::map<std::string, std::string> readOrigin;
        std::map<std::string, std::set<std::string>> readsFromSource;
        
        std::cout << "\n⏱️ Building lookup indices...\n";
        
        for (const auto& m : mappings) {
            if (std::abs(m.weight - 1.0) < 0.0001) {
                totalWeightOneReads++;
                weightOneReadsToGenome[m.genomeFile]++;
            }
            
            readCountToGenome[m.genomeFile]++;
            
            bool isCorrect = isCorrectGenomeForRead(m);
            if (isCorrect) {
                correctReadCountToGenome[m.genomeFile]++;
                correctWeightToGenomeActual[m.genomeFile] += m.weight;
            } else {
                incorrectReadCountToGenome[m.genomeFile]++;
                incorrectWeightToGenomeActual[m.genomeFile] += m.weight;
            }
            
            genomesPerRead[m.readName].insert(m.genomeFile);
            std::string sourceGenome = m.getOriginalGenome();
            if (sourceGenome != "unknown") {
                readOrigin[m.readName] = sourceGenome;
                readsFromSource[sourceGenome].insert(m.readName);
            }
        }
        
        std::cout << "✅ Indices built. Processing metrics...\n";
        
        for (const auto& wg : weightToGenome) {
            long genomeLen = getGenomeLength(wg.first);
            normalizedWeightToGenome[wg.first] = wg.second / genomeLen;
        }
        
        std::cout << "⏱️ Computing Metric 9 (Missed Reads) and FN...\n";
        
        for (const auto& rfs : readsFromSource) {
            std::string sourceGenome = rfs.first;
            const std::set<std::string>& allReadsFromSource = rfs.second;
            
            int fnCount = 0;
            
            for (const auto& readName : allReadsFromSource) {
                const auto& mappedGenomes = genomesPerRead[readName];
                
                bool wasAssignedToSource = false;
                for (const auto& genome : mappedGenomes) {
                    if (genome.find(sourceGenome) != std::string::npos) {
                        wasAssignedToSource = true;
                        break;
                    }
                }
                
                if (!wasAssignedToSource) {
                    missedReadsPerGenome[sourceGenome].insert(readName);
                    fnCount++;
                }
            }
            
            FN_perGenome[sourceGenome] = fnCount;
        }
        
        std::cout << "✅ Metric 9 & FN computed.\n";
        std::cout << "⏱️ Computing TP and FP for each genome...\n";
        
        for (const auto& genome : allGenomes) {
            std::set<std::string> distinctReadsMappedToGenome;
            
            for (const auto& m : mappings) {
                if (m.genomeFile == genome) {
                    distinctReadsMappedToGenome.insert(m.readName);
                }
            }
            
            for (const auto& readName : distinctReadsMappedToGenome) {
                std::string origin = readOrigin[readName];
                
                bool shouldBeMappedHere = (genome.find(origin) != std::string::npos && origin != "unknown");
                
                if (shouldBeMappedHere) {
                    TP_perGenome[genome]++;
                } else {
                    FP_perGenome[genome]++;
                }
            }
        }
        
        std::cout << "✅ TP and FP computed.\n";
        std::cout << "⏱️ Computing Precision, Recall, F1...\n";
        
        for (const auto& genome : allGenomes) {
            int tp = TP_perGenome[genome];
            int fp = FP_perGenome[genome];
            
            int fn = 0;
            for (const auto& rfs : readsFromSource) {
                if (genome.find(rfs.first) != std::string::npos) {
                    fn = FN_perGenome[rfs.first];
                    break;
                }
            }
            
            if (tp + fp > 0) {
                Precision_perGenome[genome] = (double)tp / (tp + fp) * 100.0;
            } else {
                Precision_perGenome[genome] = 0.0;
            }
            
            if (tp + fn > 0) {
                Recall_perGenome[genome] = (double)tp / (tp + fn) * 100.0;
            } else {
                Recall_perGenome[genome] = 0.0;
            }
            
            double prec = Precision_perGenome[genome];
            double rec = Recall_perGenome[genome];
            if (prec + rec > 0) {
                F1_perGenome[genome] = 2.0 * (prec * rec) / (prec + rec);
            } else {
                F1_perGenome[genome] = 0.0;
            }
        }
        
        std::cout << "✅ All metrics computed.\n";
    }
    
    void debugDataAnalysis() {
        std::cout << "\n" << std::string(80, '=') << "\n";
        std::cout << " MULTI-SOURCE GENOME ANALYSIS DEBUG\n";
        std::cout << std::string(80, '=') << "\n\n";
        
        std::cout << "📊 BASIC STATISTICS:\n";
        std::cout << "Total mappings (rows): " << mappings.size() << "\n";
        std::cout << "Distinct reads: " << distinctReads.size() << "\n";
        std::cout << "Reference genomes: " << allGenomes.size() << "\n\n";
    }
    
    void printStrandStatistics() {
        std::cout << "\n" << std::string(80, '=') << "\n";
        std::cout << " STRAND ORIENTATION STATISTICS\n";
        std::cout << std::string(80, '=') << "\n\n";
        
        std::cout << std::left << std::setw(35) << "Genome"
                  << std::setw(12) << "FWD"
                  << std::setw(12) << "RC"
                  << std::setw(12) << "Total"
                  << std::setw(12) << "FWD %" << "\n";
        std::cout << std::string(83, '-') << "\n";
        
        for (const auto& genome : allGenomes) {
            int fwd = strandCountFWD[genome];
            int rc = strandCountRC[genome];
            int total = fwd + rc;
            double fwdPct = (total > 0) ? (fwd * 100.0 / total) : 0.0;
            
            if (total > 0) {
                std::cout << std::left << std::setw(35) << genomeToShortName[genome]
                          << std::setw(12) << fwd
                          << std::setw(12) << rc
                          << std::setw(12) << total
                          << std::setw(12) << std::fixed << std::setprecision(1) << fwdPct << "%" << "\n";
            }
        }
        
        std::cout << "\n" << std::string(80, '=') << "\n\n";
    }
    
    void calculateAndPrintDetailedMetrics() {
        if (mappings.empty()) {
            std::cout << "No data to analyze!\n";
            return;
        }
        
        printStrandStatistics();
        std::cout << "\n✅ Analysis complete! All metrics will be exported to unified Excel sheet.\n";
    }
    
    void exportUnifiedMetrics(const std::string& filename) {
        std::ofstream file(filename);
        
        // Write header with all metric columns
        file << "Genome,Genome_Length,"
             << "FWD_Count,RC_Count,Total_Strand,FWD_Percent,RC_Percent,"
             << "Weight1_Count,Weight1_Percent,"
             << "Total_Weight,Normalized_Weight,"
             << "Read_Count,"
             << "Correct_Reads,Incorrect_Reads,Correct_Percent,Incorrect_Percent,"
             << "Correct_Weight,Incorrect_Weight,"
             << "Missed_Reads,"
             << "TP,FP,FN,Precision_Percent,Recall_Percent,F1_Score,"
             << "Weighted_Bases,RPK,TPM\n";
        
        // Calculate TPM values first
        std::map<std::string, double> rpkValues;
        std::map<std::string, double> tpmValues;
        double sumRPK = 0.0;
        
        for (const auto& wbg : weightedBasesToGenome) {
            long genomeLen = getGenomeLength(wbg.first);
            double rpk = (wbg.second / genomeLen) * 1000.0;
            rpkValues[wbg.first] = rpk;
            sumRPK += rpk;
        }
        
        for (const auto& rpk : rpkValues) {
            double tpm = (sumRPK > 0) ? (rpk.second / sumRPK) * 1e6 : 0.0;
            tpmValues[rpk.first] = tpm;
        }
        
        // Write data for each genome
        for (const auto& genome : allGenomes) {
            file << genomeToShortName[genome] << ",";
            file << getGenomeLength(genome) << ",";
            
            // Strand statistics
            int fwd = strandCountFWD[genome];
            int rc = strandCountRC[genome];
            int totalStrand = fwd + rc;
            double fwdPct = (totalStrand > 0) ? (fwd * 100.0 / totalStrand) : 0.0;
            double rcPct = (totalStrand > 0) ? (rc * 100.0 / totalStrand) : 0.0;
            file << fwd << "," << rc << "," << totalStrand << ",";
            file << std::fixed << std::setprecision(2) << fwdPct << "," << rcPct << ",";
            
            // Weight=1 reads
            int w1Count = weightOneReadsToGenome[genome];
            double w1Pct = (totalWeightOneReads > 0) ? (w1Count * 100.0 / totalWeightOneReads) : 0.0;
            file << w1Count << "," << w1Pct << ",";
            
            // Total weight and normalized weight
            double totalWeight = weightToGenome[genome];
            double normWeight = normalizedWeightToGenome[genome];
            file << std::setprecision(4) << totalWeight << ",";
            file << std::scientific << std::setprecision(6) << normWeight << ",";
            file << std::fixed;
            
            // Read count
            int readCount = readCountToGenome[genome];
            file << readCount << ",";
            
            // Correct/Incorrect reads
            int correctReads = correctReadCountToGenome[genome];
            int incorrectReads = incorrectReadCountToGenome[genome];
            double correctPct = (readCount > 0) ? (correctReads * 100.0 / readCount) : 0.0;
            double incorrectPct = (readCount > 0) ? (incorrectReads * 100.0 / readCount) : 0.0;
            file << correctReads << "," << incorrectReads << ",";
            file << std::setprecision(2) << correctPct << "," << incorrectPct << ",";
            
            // Correct/Incorrect weight
            double correctWeight = correctWeightToGenomeActual[genome];
            double incorrectWeight = incorrectWeightToGenomeActual[genome];
            file << std::setprecision(4) << correctWeight << "," << incorrectWeight << ",";
            
            // Missed reads (FN from distinct reads)
            int missedReads = 0;
            for (const auto& mrg : missedReadsPerGenome) {
                if (genome.find(mrg.first) != std::string::npos) {
                    missedReads = mrg.second.size();
                    break;
                }
            }
            file << missedReads << ",";
            
            // TP, FP, FN, Precision, Recall, F1
            int tp = TP_perGenome[genome];
            int fp = FP_perGenome[genome];
            int fn = 0;
            for (const auto& fnEntry : FN_perGenome) {
                if (genome.find(fnEntry.first) != std::string::npos) {
                    fn = fnEntry.second;
                    break;
                }
            }
            double precision = Precision_perGenome[genome];
            double recall = Recall_perGenome[genome];
            double f1 = F1_perGenome[genome];
            
            file << tp << "," << fp << "," << fn << ",";
            file << std::setprecision(2) << precision << "," << recall << "," << f1 << ",";
            
            // TPM metrics
            double weightedBases = weightedBasesToGenome[genome];
            double rpk = rpkValues[genome];
            double tpm = tpmValues[genome];
            
            file << std::setprecision(2) << weightedBases << ",";
            file << std::scientific << std::setprecision(4) << rpk << ",";
            file << std::fixed << std::setprecision(2) << tpm << "\n";
        }
        
        file.close();
        std::cout << "  ✓ Unified metrics exported to: " << filename << "\n";
    }
    
    void exportToExcel(const std::string& baseFilename) {
        std::cout << "\n📊 EXPORTING RESULTS TO EXCEL FILE...\n";
        std::cout << std::string(75, '=') << "\n";
        
        std::string unifiedCSV = baseFilename + "_AllMetrics_Unified.csv";
        exportUnifiedMetrics(unifiedCSV);
        
        std::string pythonScript = baseFilename + "_create_excel.py";
        createPythonScript(pythonScript, baseFilename, unifiedCSV);
        
        std::cout << "\n✅ CSV file created successfully!\n";
        std::cout << "\n📝 TO CREATE EXCEL FILE:\n";
        std::cout << "   Run: python " << pythonScript << "\n";
        std::cout << "   This will create: " << baseFilename << ".xlsx\n";
        std::cout << std::string(75, '=') << "\n\n";
    }
    
    void createPythonScript(const std::string& scriptName, const std::string& baseFilename, 
                           const std::string& csvFile) {
        std::ofstream script(scriptName);
        
        script << "#!/usr/bin/env python3\n";
        script << "# Auto-generated script to create Excel file with formatted metrics\n\n";
        script << "import pandas as pd\n";
        script << "import os\n\n";
        
        script << "print('Creating Excel file with all genome metrics...')\n\n";
        
        script << "try:\n";
        script << "    import openpyxl\n";
        script << "except ImportError:\n";
        script << "    print('ERROR: openpyxl not found. Install with: pip install openpyxl')\n";
        script << "    exit(1)\n\n";
        
        script << "# Read the unified CSV\n";
        script << "csv_file = '" << csvFile << "'\n";
        script << "if not os.path.exists(csv_file):\n";
        script << "    print(f'ERROR: {csv_file} not found!')\n";
        script << "    exit(1)\n\n";
        
        script << "df = pd.read_csv(csv_file)\n";
        script << "excel_file = '" << baseFilename << ".xlsx'\n\n";
        
        script << "# Create Excel writer with formatting\n";
        script << "with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:\n";
        script << "    df.to_excel(writer, sheet_name='All_Genome_Metrics', index=False)\n";
        script << "    \n";
        script << "    # Auto-adjust column widths\n";
        script << "    worksheet = writer.sheets['All_Genome_Metrics']\n";
        script << "    for column in worksheet.columns:\n";
        script << "        max_length = 0\n";
        script << "        column_letter = column[0].column_letter\n";
        script << "        for cell in column:\n";
        script << "            try:\n";
        script << "                if len(str(cell.value)) > max_length:\n";
        script << "                    max_length = len(str(cell.value))\n";
        script << "            except:\n";
        script << "                pass\n";
        script << "        adjusted_width = min(max_length + 2, 50)\n";
        script << "        worksheet.column_dimensions[column_letter].width = adjusted_width\n\n";
        
        script << "print(f'✅ Excel file created: {excel_file}')\n";
        script << "print(f'   Total genomes: {len(df)}')\n";
        script << "print(f'   Total metrics per genome: {len(df.columns)}')\n";
        
        script.close();
        
        #ifdef __unix__
        chmod(scriptName.c_str(), 0755);
        #endif
        
        std::cout << "  ✓ Python script created: " << scriptName << "\n";
    }
};

int main(int argc, char* argv[]) {
    try {
        // Argument (optional): [weighted_csv] written by analyze_coverage
        std::string filename = (argc > 1) ? std::string(argv[1]) : std::string("allReferences_withRC_exactmatchMaxDist3_GCF_000013265.1_ASM1326v1_genomic_ART_sample_reads_length_200_cov5_weighted.csv");
        
        std::string baseFilename = filename;
        size_t csv_pos = baseFilename.rfind(".csv");
        if (csv_pos != std::string::npos) {
            baseFilename = baseFilename.substr(0, csv_pos);
        }
        
        size_t weighted_pos = baseFilename.rfind("_weighted");
        if (weighted_pos != std::string::npos) {
            baseFilename = baseFilename.substr(0, weighted_pos);
        }
        baseFilename = baseFilename + "_unifiedSheet";
        
        std::cout << "Input file: " << filename << "\n";
        std::cout << "Output base name: " << baseFilename << "\n\n";
        
        MultiSourceAnalyzer analyzer;
        analyzer.loadData(filename);
        analyzer.calculateAndPrintDetailedMetrics();
        analyzer.exportToExcel(baseFilename);
        
        std::cout << "\n✅ Analysis complete!\n";
        std::cout << "\n📋 NEXT STEPS:\n";
        std::cout << "   Run: python " << baseFilename << "_create_excel.py\n";
        std::cout << "   (Requires: pip install pandas openpyxl)\n\n";
        
    } catch (const std::exception& e) {
        std::cerr << "❌ Error: " << e.what() << "\n";
        return 1;
    }
    
    return 0;
}