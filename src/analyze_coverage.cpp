 #include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <iomanip>
#include <set>
#include <memory>

struct ReadMatch
{
    std::string genomeName;
    std::string readName;
    int readLength;
    int refIndex;
    int exactMatchCount;
    std::string strand;  // Added strand field (FWD or RC)
    double weight;
};

struct GenomeInfo
{
    std::string name;
    long length;
    long totalBases;
    double totalWeightedBases;
    std::vector<bool> covered;
    long readCount;
    double weightedReadCount;

    GenomeInfo(const std::string &n, long len) : name(n), length(len), totalBases(0), totalWeightedBases(0),
                                                 covered(len, false), readCount(0), weightedReadCount(0) {}
};

// Function to parse CSV line
std::vector<std::string> parseCSVLine(const std::string &line)
{
    std::vector<std::string> fields;
    std::stringstream ss(line);
    std::string field;

    while (std::getline(ss, field, ','))
    {
        // Trim whitespace
        field.erase(0, field.find_first_not_of(" \t\r\n"));
        field.erase(field.find_last_not_of(" \t\r\n") + 1);
        fields.push_back(field);
    }

    return fields;
}

// Get base name without extension
std::string getBaseName(const std::string &filename)
{
    size_t lastDot = filename.find_last_of('.');
    if (lastDot != std::string::npos)
    {
        return filename.substr(0, lastDot);
    }
    return filename;
}

// Load reference genomes
std::map<std::string, std::shared_ptr<GenomeInfo>> loadReferenceGenomes(const std::string &filename)
{
    std::map<std::string, std::shared_ptr<GenomeInfo>> genomes;
    std::ifstream file(filename);

    if (!file.is_open())
    {
        std::cerr << "Error opening reference genome file: " << filename << std::endl;
        return genomes;
    }

    std::string line;
    // Skip header
    std::getline(file, line);

    while (std::getline(file, line))
    {
        std::vector<std::string> fields = parseCSVLine(line);
        if (fields.size() >= 2)
        {
            std::string name = fields[0];
            long length = std::stol(fields[1]);
            genomes[name] = std::make_shared<GenomeInfo>(name, length);
        }
    }

    file.close();
    return genomes;
}

// Load read matches
std::vector<ReadMatch> loadReadMatches(const std::string &filename)
{
    std::vector<ReadMatch> reads;
    std::ifstream file(filename);

    if (!file.is_open())
    {
        throw std::runtime_error("Cannot open merge file: " + filename);
    }

    std::string line;
    std::getline(file, line); // Skip first header
    std::getline(file, line); // Skip second header

    while (std::getline(file, line))
    {
        auto fields = parseCSVLine(line);
        if (fields.size() >= 6)  // Updated to expect at least 6 fields
        {
            ReadMatch read;
            read.genomeName = fields[0];
            read.readName = fields[1];
            read.readLength = std::stoi(fields[2]);
            read.refIndex = std::stol(fields[3]);
            read.exactMatchCount = std::stoi(fields[4]);
            read.strand = fields[5];  // Read strand information

            reads.push_back(read);
        }
    }

    file.close();
    std::cout << "Loaded " << reads.size() << " read matches\n";
    return reads;
}

// Calculate weights
void calculateWeights(std::vector<ReadMatch> &matches)
{
    std::map<std::string, std::set<std::string>> readToGenomes;

    // Build map of reads to genomes
    for (const auto &match : matches)
    {
        readToGenomes[match.readName].insert(match.genomeName);
    }

    // Update weights
    for (auto &match : matches)
    {
        int numGenomes = readToGenomes[match.readName].size();
       // match.weight = 1.0 / numGenomes;
       match.weight = 1.0 / std::pow(2.0, numGenomes - 1);
    }
}

// Save weighted CSV
void saveWeightedCSV(const std::vector<ReadMatch> &matches, const std::string &mergeFile)
{
    std::string baseName = getBaseName(mergeFile);
    std::string outputFilename = baseName + "_weighted.csv";
    std::ofstream outFile(outputFilename);

    if (!outFile.is_open())
    {
        std::cerr << "Error creating output file: " << outputFilename << std::endl;
        return;
    }

    // Write header with strand column
    outFile << "GenomeFile,ReadName,ReadLength,ReferenceIndex,ExactMatchCount,Strand,Weight\n";

    // Write data
    for (const auto &match : matches)
    {
        outFile << match.genomeName << ","
                << match.readName << ","
                << match.readLength << ","
                << match.refIndex << ","
                << match.exactMatchCount << ","
                << match.strand << ","  // Include strand in output
                << std::fixed << std::setprecision(6) << match.weight << "\n";
    }

    outFile.close();
    std::cout << "Weighted data saved to: " << outputFilename << std::endl;
}

// Calculate coverage
void calculateCoverage(std::vector<ReadMatch> &matches,
                       std::map<std::string, std::shared_ptr<GenomeInfo>> &genomes,
                       const std::string &mergeFile)
{
    // Track unique reads per genome
    std::map<std::string, std::set<std::string>> genomeReads;

    // Track strand statistics
    std::map<std::string, std::pair<int, int>> strandCounts; // FWD, RC counts per genome

    // Process matches
    for (const auto &match : matches)
    {
        auto it = genomes.find(match.genomeName);
        if (it != genomes.end())
        {
            auto genome = it->second;

            // Mark covered positions
            int endPos = std::min(match.refIndex + match.readLength, (int)genome->length);
            for (int i = match.refIndex; i < endPos; i++)
            {
                genome->covered[i] = true;
            }

            // Count reads (only count each read once per genome)
            if (genomeReads[match.genomeName].insert(match.readName).second)
            {
                genome->readCount++;
                genome->weightedReadCount += match.weight;
            }

            // Update totals
            genome->totalBases += match.readLength;
            genome->totalWeightedBases += match.readLength * match.weight;

            // Track strand counts
            if (match.strand == "FWD")
            {
                strandCounts[match.genomeName].first++;
            }
            else if (match.strand == "RC")
            {
                strandCounts[match.genomeName].second++;
            }
        }
    }

    // Calculate total reads
    std::set<std::string> allReads;
    long totalReadCount = 0;
    double totalWeightedReadCount = 0;

    for (const auto &match : matches)
    {
        allReads.insert(match.readName);
    }

    // Count total reads per genome
    for (const auto &pair : genomes)
    {
        totalReadCount += pair.second->readCount;
        totalWeightedReadCount += pair.second->weightedReadCount;
    }

    // Calculate metrics
    long totalBases = 0;
    double totalWeightedBases = 0;

    // Print header
    std::cout << "\nCoverage Analysis Results:\n";
    std::cout << std::string(150, '=') << "\n";
    std::cout << std::left << std::setw(30) << "Genome"
              << std::right << std::setw(12) << "Length"
              << std::setw(12) << "ReadCov"
              << std::setw(12) << "WReadCov"
              << std::setw(10) << "Breadth%"
              << std::setw(10) << "RelAb%"
              << std::setw(10) << "WRelAb%"
              << std::setw(10) << "ReadRAb%"
              << std::setw(10) << "WReadRAb%"
              << "\n";
    std::cout << std::string(150, '-') << "\n";

    // Calculate totals first
    for (const auto &pair : genomes)
    {
        totalBases += pair.second->totalBases;
        totalWeightedBases += pair.second->totalWeightedBases;
    }

    // Prepare output file
    std::string baseName = getBaseName(mergeFile);
    std::string outputFilename = baseName + "_coverage_results_pow.csv";
    std::ofstream outFile(outputFilename);
    outFile << "Genome,Length,ReadCoverage,WeightedReadCoverage,Breadth%,RelativeAbundance%,WeightedRelativeAbundance%,ReadRelativeAbundance%,WeightedReadRelativeAbundance%,FWD_Count,RC_Count\n";

    // Print results
    for (const auto &pair : genomes)
    {
        auto genome = pair.second;

        // Calculate metrics
        double readCoverage = static_cast<double>(genome->totalBases) / genome->length;
        double weightedReadCoverage = genome->totalWeightedBases / genome->length;

        int coveredBases = std::count(genome->covered.begin(), genome->covered.end(), true);
        double breadth = (static_cast<double>(coveredBases) / genome->length) * 100.0;

        double relAbundance = totalBases > 0 ? (static_cast<double>(genome->totalBases) / totalBases) * 100.0 : 0.0;
        double weightedRelAbundance = totalWeightedBases > 0 ? (genome->totalWeightedBases / totalWeightedBases) * 100.0 : 0.0;

        double readRelAbundance = totalReadCount > 0 ? (100.0 * genome->readCount / totalReadCount) : 0.0;
        double weightedReadRelAbundance = totalWeightedReadCount > 0 ? (100.0 * genome->weightedReadCount / totalWeightedReadCount) : 0.0;

        // Get strand counts
        int fwdCount = strandCounts[genome->name].first;
        int rcCount = strandCounts[genome->name].second;

        // Print to console
        std::cout << std::left << std::setw(30) << genome->name
                  << std::right << std::setw(12) << genome->length
                  << std::fixed << std::setprecision(2)
                  << std::setw(12) << readCoverage
                  << std::setw(12) << weightedReadCoverage
                  << std::setw(10) << breadth
                  << std::setw(10) << relAbundance
                  << std::setw(10) << weightedRelAbundance
                  << std::setw(10) << readRelAbundance
                  << std::setw(10) << weightedReadRelAbundance
                  << "\n";

        // Write to CSV
        outFile << genome->name << ","
                << genome->length << ","
                << std::fixed << std::setprecision(4) << readCoverage << ","
                << weightedReadCoverage << ","
                << std::setprecision(2) << breadth << ","
                << relAbundance << ","
                << weightedRelAbundance << ","
                << readRelAbundance << ","
                << weightedReadRelAbundance << ","
                << fwdCount << ","
                << rcCount << "\n";
    }

    std::cout << std::string(150, '=') << "\n";

    // Print summary statistics
    std::cout << "\nSummary Statistics:\n";
    std::cout << "Total unique reads: " << allReads.size() << "\n";
    std::cout << "Total read-genome mappings: " << matches.size() << "\n";
    std::cout << "Total bases mapped: " << totalBases << "\n";
    std::cout << "Total weighted bases: " << static_cast<long>(totalWeightedBases) << "\n";

    outFile.close();
    std::cout << "\nResults saved to: " << outputFilename << std::endl;
}

int main(int argc, char* argv[])
{
    // Arguments (optional): [mapping_csv] [genome_lengths_csv]
    const std::string mergeFile = (argc > 1) ? std::string(argv[1]) : std::string("allReferences_withRC_exactmatchMaxDist3_GCF_000013265.1_ASM1326v1_genomic_ART_sample_reads_length_200_cov5.csv");
    const std::string referenceFile = (argc > 2) ? std::string(argv[2]) : std::string("all_reference_genome_lengths.csv");
  
    
    std::cout << "Loading reference genomes from: " << referenceFile << std::endl;
    auto genomes = loadReferenceGenomes(referenceFile);

    if (genomes.empty())
    {
        std::cerr << "No genomes loaded. Exiting." << std::endl;
        return 1;
    }

    std::cout << "Loaded " << genomes.size() << " reference genomes" << std::endl;

    std::cout << "Loading read matches from: " << mergeFile << std::endl;
    auto matches = loadReadMatches(mergeFile);

    if (matches.empty())
    {
        std::cerr << "No read matches loaded. Exiting." << std::endl;
        return 1;
    }

    std::cout << "Loaded " << matches.size() << " read matches" << std::endl;

    std::cout << "Calculating weights..." << std::endl;
    calculateWeights(matches);

    std::cout << "Saving weighted data..." << std::endl;
    saveWeightedCSV(matches, mergeFile);

    std::cout << "Calculating coverage..." << std::endl;
    calculateCoverage(matches, genomes, mergeFile);

    return 0;
}