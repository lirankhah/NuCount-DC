// saving exact match segments with reads - WITH REVERSE COMPLEMENT
#include <iostream>
#include <iomanip>
#include <utility>
#include <string>
#include <cstring>
#include <fstream>
#include <algorithm>
#include <iterator>
#include <pthread.h>
#include <vector>
#include <cmath>
#include <ctime>
#include <thread>
#include <filesystem>
#include <algorithm>
namespace fs = std::filesystem;
using namespace std;

// Add mutex for CSV file writing
pthread_mutex_t csv_mutex;
ofstream csv_file;

// Structure to store read names
struct ReadInfo
{
    string name;
    long length;
};
vector<ReadInfo> readInfos;

// Modified structure to store characters of sample, RC, and reference genome
struct GenomeData
{
    char *sampleGenome;
    char *sampleGenomeRC;      // Reverse complement
    char *referenceGenome;
    long *samplePositions;
    long *samplePositionsRC;   // Positions for RC reads
};

// Global genome data
GenomeData genomeData;

// Helper function to get reverse complement of a nucleotide
char getReverseComplementNucleotide(char nucleotide)
{
    switch (nucleotide)
    {
    case 'A':
        return 'T';
    case 'T':
        return 'A';
    case 'G':
        return 'C';
    case 'C':
        return 'G';
    case 'N':
        return 'N';
    default:
        return nucleotide;
    }
}

int CPU_count_func()
{
    return std::thread::hardware_concurrency();
}

long *Ref_A;
long *Ref_C;
long *Ref_G;
long *Ref_T;

long *Sample_A;
long *Sample_C;
long *Sample_G;
long *Sample_T;

long *Sample_A_RC;
long *Sample_C_RC;
long *Sample_G_RC;
long *Sample_T_RC;

int MaxDist =3;

pthread_mutex_t candid_counter_mutex;
long candid_counter;

int const ReadLnLen = 250;

// Modified ThreadArgs to include reverse complement flag
struct ThreadArgs
{
    int thread_id;
    long start_read;
    long end_read;
    long *SampleReadsLength;
    long RefernceGenomeLength;
    long *Ref_A;
    long *Ref_C;
    long *Ref_G;
    long *Ref_T;
    string genomeFile;
    long SampleGenomeLength;
    bool isReverseComplement;
};

long long getfilesize(FILE *fpt)
{
    size_t pos = ftell(fpt);
    fseek(fpt, 0, SEEK_END);
    size_t length = ftell(fpt);
    fseek(fpt, pos, SEEK_SET);
    return length;
}

long long getStreamFileSize(fstream &infile)
{
    infile.seekg(0, ios::end);
    size_t length = infile.tellg();
    infile.seekg(0, ios::beg);
    return length;
}

long getFileLineCount(string fileName)
{
    long LintCount = 0;
    fstream inFile;

    inFile.open(fileName, ios::in);
    if (inFile.is_open())
    {
        LintCount = count(istreambuf_iterator<char>(inFile), istreambuf_iterator<char>(), '\n');
        inFile.seekg(0, ios::beg);
        inFile.close();
    }

    return LintCount;
}

char *ReadReferenceGenome(string RefrenceFile, long &GenomeLength)
{
    char *cstr = new char[RefrenceFile.length() + 1];
    strcpy(cstr, RefrenceFile.c_str());

    FILE *FP;
    FP = fopen(cstr, "r");

    long long fsize = getfilesize(FP);

    char lineContent[ReadLnLen];
    long ReadCounter = 1;

    char *Buffer = (char *)malloc((fsize + 1) * sizeof(char *));
    char *temp = Buffer;

    while (fgets(lineContent, ReadLnLen, (FILE *)FP))
    {
        if (lineContent[0] == '>')
            continue;
        int linelength = strlen(lineContent);

        for (int j = 0; j < linelength; j++)
        {
            char Nucleoid = toupper(lineContent[j]);
            if (Nucleoid == 'A' || Nucleoid == 'T' || Nucleoid == 'G' || Nucleoid == 'C' || Nucleoid == 'N')
            {
                *Buffer++ = Nucleoid;
                ReadCounter++;
            }
        }
    }

    *Buffer = '\0';
    GenomeLength = ReadCounter - 1;
    fclose(FP);
    delete[] cstr;
    return temp;
}

// Modified function to read sample genome and create reverse complement
pair<char *, char *> ReadSampleGenomeWithRC(const string &fastqFile, long &totalLength,
                                            long *readLengths, long *readPositions,
                                            long *readPositionsRC, ofstream &logFile)
{
    string line;
    fstream file;
    file.open(fastqFile, ios::in);

    if (!file.is_open())
    {
        logFile << "Error: Unable to open file " << fastqFile << endl;
        return make_pair(nullptr, nullptr);
    }

    // Get file size
    long long fileSize = getStreamFileSize(file);
    long readCount = 0;
    long nucleotideCount = 0;

    // Allocate memory for both forward and reverse complement sequences
    char *buffer = (char *)malloc((fileSize + 1) * sizeof(char));
    char *bufferRC = (char *)malloc((fileSize + 1) * sizeof(char));
    char *bufferStart = buffer;
    char *bufferRCStart = bufferRC;

    if (!buffer || !bufferRC)
    {
        logFile << "Error: Memory allocation failed" << endl;
        file.close();
        if (buffer)
            free(buffer);
        if (bufferRC)
            free(bufferRC);
        return make_pair(nullptr, nullptr);
    }

    long lineCounter = 0;
    ReadInfo readInfo;
    long currentPosition = 0;

    while (getline(file, line))
    {
        // Add safety check for empty lines
        if (line.empty())
        {
            lineCounter++;
            continue;
        }

        // Process 4 lines at a time
        switch (lineCounter % 4)
        {
        case 0: // Identifier line (starts with @)
            if (line[0] != '@')
            {
                continue;
            }
            readInfo = ReadInfo();
            readInfo.name = line;
            readInfos.push_back(readInfo);
            break;

        case 1: // Sequence line
        {
            long lineLength = line.length();
            
            // Temporary storage for this read
            char *tempRead = new char[lineLength + 1];
            long validNucleotides = 0;

            // Process sequence - collect valid nucleotides
            for (long j = 0; j < lineLength; j++)
            {
                char nucleotide = toupper(line[j]);
                if (nucleotide == 'A' || nucleotide == 'T' ||
                    nucleotide == 'G' || nucleotide == 'C' || nucleotide == 'N')
                {
                    tempRead[validNucleotides++] = nucleotide;
                }
            }
            tempRead[validNucleotides] = '\0';

            // Store sequence length
            readLengths[readCount] = validNucleotides;
            readInfos[readCount].length = validNucleotides;

            // Store the starting position of this read in both buffers
            readPositions[readCount] = currentPosition;
            readPositionsRC[readCount] = currentPosition;

            // Copy forward sequence to buffer
            for (long j = 0; j < validNucleotides; j++)
            {
                *buffer++ = tempRead[j];
            }

            // Create and copy reverse complement to bufferRC
            for (long j = 0; j < validNucleotides; j++)
            {
                *bufferRC++ = getReverseComplementNucleotide(tempRead[validNucleotides - 1 - j]);
            }

            nucleotideCount += validNucleotides;
            currentPosition += validNucleotides;
            readCount++;
            delete[] tempRead;
        }
        break;

        case 2: // '+' line
            if (line[0] != '+')
            {
                logFile << "Warning: Invalid FASTQ format at line " << lineCounter + 1 << endl;
            }
            break;

        case 3: // Quality score line
            // Skip quality scores as they're not needed
            break;
        }
        lineCounter++;
    }

    file.close();
    *buffer = '\0';
    *bufferRC = '\0';
    totalLength = nucleotideCount;

    logFile << "Processed reads: " << readCount << endl;
    logFile << "Total nucleotides: " << nucleotideCount << endl;

    return make_pair(bufferStart, bufferRCStart);
}

// The cumulative count of each nucleotide from the beginning of the array to the current index is stored in the respective array.
void Extract_GenomeMap(char *Genome, long *Buffer_A, long *Buffer_C, long *Buffer_G, long *Buffer_T)
{
    long Atmp = 0, Ctmp = 0, Gtmp = 0, Ttmp = 0;
    char ch = *Genome++;
    long index = 0;

    while (ch != '\0')
    {
        switch (ch)
        {
        case 'A':
            Atmp = 1;
            break;
        case 'C':
            Ctmp = 1;
            break;
        case 'G':
            Gtmp = 1;
            break;
        case 'T':
            Ttmp = 1;
            break;
        }

        Atmp += *(Buffer_A + index);
        Ctmp += *(Buffer_C + index);
        Gtmp += *(Buffer_G + index);
        Ttmp += *(Buffer_T + index);

        index++;

        *(Buffer_A + index) = Atmp;
        *(Buffer_C + index) = Ctmp;
        *(Buffer_G + index) = Gtmp;
        *(Buffer_T + index) = Ttmp;

        Atmp = 0;
        Ctmp = 0;
        Gtmp = 0;
        Ttmp = 0;
        ch = *Genome++;
    }
}

// Modified processReads function to handle both forward and reverse complement
void *processReads(void *args)
{
    ThreadArgs *threadArgs = (ThreadArgs *)args;
    long start_read = threadArgs->start_read;
    long end_read = threadArgs->end_read;
    long *SampleReadsLength = threadArgs->SampleReadsLength;
    long RefernceGenomeLength = threadArgs->RefernceGenomeLength;
    long SampleGenomeLength = threadArgs->SampleGenomeLength;
    long *Ref_A = threadArgs->Ref_A;
    long *Ref_C = threadArgs->Ref_C;
    long *Ref_G = threadArgs->Ref_G;
    long *Ref_T = threadArgs->Ref_T;
    bool isRC = threadArgs->isReverseComplement;

    // Choose the appropriate genome and positions based on RC flag
    char *currentSampleGenome = isRC ? genomeData.sampleGenomeRC : genomeData.sampleGenome;
    long *currentSamplePositions = isRC ? genomeData.samplePositionsRC : genomeData.samplePositions;
    long *Current_Sample_A = isRC ? Sample_A_RC : Sample_A;
    long *Current_Sample_C = isRC ? Sample_C_RC : Sample_C;
    long *Current_Sample_G = isRC ? Sample_G_RC : Sample_G;
    long *Current_Sample_T = isRC ? Sample_T_RC : Sample_T;
    string strandType = isRC ? "RC" : "FWD";

    long ReadLen;
    long QuarterLen;
    long LQS_Offset;
    long Middle_Offset;
    long RQS_Offset;

    long ReadA_Count;
    long ReadC_Count;
    long ReadG_Count;
    long ReadT_Count;

    long ReadMA_Count;
    long ReadMC_Count;
    long ReadMG_Count;
    long ReadMT_Count;

    long ReadRQA_Count;
    long ReadRQC_Count;
    long ReadRQG_Count;
    long ReadRQT_Count;

    long ReadLQA_Count;
    long ReadLQC_Count;
    long ReadLQG_Count;
    long ReadLQT_Count;

    long ReadLQ2A_Count;
    long ReadLQ2C_Count;
    long ReadLQ2G_Count;
    long ReadLQ2T_Count;

    long ReadRQ1A_Count;
    long ReadRQ1C_Count;
    long ReadRQ1G_Count;
    long ReadRQ1T_Count;

    long RefA_Count;
    long RefC_Count;
    long RefG_Count;
    long RefT_Count;

    long RefA_ML_Count;
    long RefC_ML_Count;
    long RefG_ML_Count;
    long RefT_ML_Count;

    long RefA_QL2_Count;
    long RefC_QL2_Count;
    long RefG_QL2_Count;
    long RefT_QL2_Count;

    long RefA_QR1_Count;
    long RefC_QR1_Count;
    long RefG_QR1_Count;
    long RefT_QR1_Count;

    long RefA_QR2_Count;
    long RefC_QR2_Count;
    long RefG_QR2_Count;
    long RefT_QR2_Count;

    long AllDist;
    long LMidDist;
    long RQ1Dist;
    long RQ2Dist;
    long LQDist;
    long LQ2Dist;

    for (long Readindex = start_read; Readindex < end_read; Readindex++)
    {
        ReadLen = *(SampleReadsLength + Readindex);

        QuarterLen = ReadLen / 4;
        Middle_Offset = ReadLen / 2;
        LQS_Offset = QuarterLen;
        RQS_Offset = ReadLen - QuarterLen;

        // Use the actual read position stored in current positions array
        long actualReadPos = currentSamplePositions[Readindex];

        long *Sample_A_S_P = Current_Sample_A + actualReadPos;
        long *Sample_C_S_P = Current_Sample_C + actualReadPos;
        long *Sample_G_S_P = Current_Sample_G + actualReadPos;
        long *Sample_T_S_P = Current_Sample_T + actualReadPos;

        long *Sample_A_LQS_P = Sample_A_S_P + LQS_Offset;
        long *Sample_C_LQS_P = Sample_C_S_P + LQS_Offset;
        long *Sample_G_LQS_P = Sample_G_S_P + LQS_Offset;
        long *Sample_T_LQS_P = Sample_T_S_P + LQS_Offset;

        long *Sample_A_M_P = Sample_A_S_P + Middle_Offset;
        long *Sample_C_M_P = Sample_C_S_P + Middle_Offset;
        long *Sample_G_M_P = Sample_G_S_P + Middle_Offset;
        long *Sample_T_M_P = Sample_T_S_P + Middle_Offset;

        long *Sample_A_RQS_P = Sample_A_S_P + RQS_Offset;
        long *Sample_C_RQS_P = Sample_C_S_P + RQS_Offset;
        long *Sample_G_RQS_P = Sample_G_S_P + RQS_Offset;
        long *Sample_T_RQS_P = Sample_T_S_P + RQS_Offset;

        long *Sample_A_E_P = Sample_A_S_P + ReadLen;
        long *Sample_C_E_P = Sample_C_S_P + ReadLen;
        long *Sample_G_E_P = Sample_G_S_P + ReadLen;
        long *Sample_T_E_P = Sample_T_S_P + ReadLen;

        ReadA_Count = (*(Sample_A_E_P)) - (*(Sample_A_S_P));
        ReadC_Count = (*(Sample_C_E_P)) - (*(Sample_C_S_P));
        ReadG_Count = (*(Sample_G_E_P)) - (*(Sample_G_S_P));
        ReadT_Count = (*(Sample_T_E_P)) - (*(Sample_T_S_P));

        ReadMA_Count = (*(Sample_A_M_P)) - (*(Sample_A_S_P));
        ReadMC_Count = (*(Sample_C_M_P)) - (*(Sample_C_S_P));
        ReadMG_Count = (*(Sample_G_M_P)) - (*(Sample_G_S_P));
        ReadMT_Count = (*(Sample_T_M_P)) - (*(Sample_T_S_P));

        ReadLQA_Count = (*(Sample_A_LQS_P)) - (*(Sample_A_S_P));
        ReadLQC_Count = (*(Sample_C_LQS_P)) - (*(Sample_C_S_P));
        ReadLQG_Count = (*(Sample_G_LQS_P)) - (*(Sample_G_S_P));
        ReadLQT_Count = (*(Sample_T_LQS_P)) - (*(Sample_T_S_P));

        ReadLQ2A_Count = ReadMA_Count - ReadLQA_Count;
        ReadLQ2C_Count = ReadMC_Count - ReadLQC_Count;
        ReadLQ2G_Count = ReadMG_Count - ReadLQG_Count;
        ReadLQ2T_Count = ReadMT_Count - ReadLQT_Count;

        ReadRQA_Count = (*(Sample_A_RQS_P)) - (*(Sample_A_M_P));
        ReadRQC_Count = (*(Sample_C_RQS_P)) - (*(Sample_C_M_P));
        ReadRQG_Count = (*(Sample_G_RQS_P)) - (*(Sample_G_M_P));
        ReadRQT_Count = (*(Sample_T_RQS_P)) - (*(Sample_T_M_P));

        ReadRQ1A_Count = ReadA_Count - ReadMA_Count - ReadRQA_Count;
        ReadRQ1C_Count = ReadC_Count - ReadMC_Count - ReadRQC_Count;
        ReadRQ1G_Count = ReadG_Count - ReadMG_Count - ReadRQG_Count;
        ReadRQ1T_Count = ReadT_Count - ReadMT_Count - ReadRQT_Count;

        // Check if the read position is valid
        if ((actualReadPos + ReadLen) <= SampleGenomeLength)
        {
            for (long i = 0; i < RefernceGenomeLength - ReadLen; i++)
            {
                long *Ref_A_S_P = Ref_A + i;
                long *Ref_C_S_P = Ref_C + i;
                long *Ref_G_S_P = Ref_G + i;
                long *Ref_T_S_P = Ref_T + i;

                long *Ref_A_LQS_P = Ref_A_S_P + LQS_Offset;
                long *Ref_C_LQS_P = Ref_C_S_P + LQS_Offset;
                long *Ref_G_LQS_P = Ref_G_S_P + LQS_Offset;
                long *Ref_T_LQS_P = Ref_T_S_P + LQS_Offset;

                long *Ref_A_M_P = Ref_A_S_P + Middle_Offset;
                long *Ref_C_M_P = Ref_C_S_P + Middle_Offset;
                long *Ref_G_M_P = Ref_G_S_P + Middle_Offset;
                long *Ref_T_M_P = Ref_T_S_P + Middle_Offset;

                long *Ref_A_RQS_P = Ref_A_S_P + RQS_Offset;
                long *Ref_C_RQS_P = Ref_C_S_P + RQS_Offset;
                long *Ref_G_RQS_P = Ref_G_S_P + RQS_Offset;
                long *Ref_T_RQS_P = Ref_T_S_P + RQS_Offset;

                long *Ref_A_E_P = Ref_A_S_P + ReadLen;
                long *Ref_C_E_P = Ref_C_S_P + ReadLen;
                long *Ref_G_E_P = Ref_G_S_P + ReadLen;
                long *Ref_T_E_P = Ref_T_S_P + ReadLen;

                RefA_Count = (*(Ref_A_E_P)) - (*(Ref_A_S_P));
                RefC_Count = (*(Ref_C_E_P)) - (*(Ref_C_S_P));
                RefG_Count = (*(Ref_G_E_P)) - (*(Ref_G_S_P));
                RefT_Count = (*(Ref_T_E_P)) - (*(Ref_T_S_P));

                AllDist = abs(RefA_Count - ReadA_Count) + abs(RefC_Count - ReadC_Count) +
                          abs(RefG_Count - ReadG_Count) + abs(RefT_Count - ReadT_Count);

                if (AllDist < MaxDist)
                {
                    RefA_ML_Count = (*(Ref_A_M_P)) - (*(Ref_A_S_P));
                    RefC_ML_Count = (*(Ref_C_M_P)) - (*(Ref_C_S_P));
                    RefG_ML_Count = (*(Ref_G_M_P)) - (*(Ref_G_S_P));
                    RefT_ML_Count = (*(Ref_T_M_P)) - (*(Ref_T_S_P));

                    LMidDist = abs(RefA_ML_Count - ReadMA_Count) + abs(RefC_ML_Count - ReadMC_Count) +
                               abs(RefG_ML_Count - ReadMG_Count) + abs(RefT_ML_Count - ReadMT_Count);

                    if (LMidDist < MaxDist)
                    {
                        RefA_Count = (*(Ref_A_LQS_P)) - (*(Ref_A_S_P));
                        RefC_Count = (*(Ref_C_LQS_P)) - (*(Ref_C_S_P));
                        RefG_Count = (*(Ref_G_LQS_P)) - (*(Ref_G_S_P));
                        RefT_Count = (*(Ref_T_LQS_P)) - (*(Ref_T_S_P));

                        LQDist = abs(RefA_Count - ReadLQA_Count) + abs(RefC_Count - ReadLQC_Count) +
                                 abs(RefG_Count - ReadLQG_Count) + abs(RefT_Count - ReadLQT_Count);

                        if (LQDist < MaxDist)
                        {
                            RefA_QL2_Count = (*(Ref_A_M_P)) - (*(Ref_A_LQS_P));
                            RefC_QL2_Count = (*(Ref_C_M_P)) - (*(Ref_C_LQS_P));
                            RefG_QL2_Count = (*(Ref_G_M_P)) - (*(Ref_G_LQS_P));
                            RefT_QL2_Count = (*(Ref_T_M_P)) - (*(Ref_T_LQS_P));

                            LQ2Dist = abs(RefA_QL2_Count - ReadLQ2A_Count) + abs(RefC_QL2_Count - ReadLQ2C_Count) +
                                      abs(RefG_QL2_Count - ReadLQ2G_Count) + abs(RefT_QL2_Count - ReadLQ2T_Count);

                            RefA_QR1_Count = (*(Ref_A_RQS_P)) - (*(Ref_A_M_P));
                            RefC_QR1_Count = (*(Ref_C_RQS_P)) - (*(Ref_C_M_P));
                            RefG_QR1_Count = (*(Ref_G_RQS_P)) - (*(Ref_G_M_P));
                            RefT_QR1_Count = (*(Ref_T_RQS_P)) - (*(Ref_T_M_P));

                            RQ1Dist = abs(RefA_QR1_Count - ReadRQA_Count) + abs(RefC_QR1_Count - ReadRQC_Count) +
                                      abs(RefG_QR1_Count - ReadRQG_Count) + abs(RefT_QR1_Count - ReadRQT_Count);

                            RefA_QR2_Count = (*(Ref_A_E_P)) - (*(Ref_A_RQS_P));
                            RefC_QR2_Count = (*(Ref_C_E_P)) - (*(Ref_C_RQS_P));
                            RefG_QR2_Count = (*(Ref_G_E_P)) - (*(Ref_G_RQS_P));
                            RefT_QR2_Count = (*(Ref_T_E_P)) - (*(Ref_T_RQS_P));

                            RQ2Dist = abs(RefA_QR2_Count - ReadRQ1A_Count) + abs(RefC_QR2_Count - ReadRQ1C_Count) +
                                      abs(RefG_QR2_Count - ReadRQ1G_Count) + abs(RefT_QR2_Count - ReadRQ1T_Count);

                            if ((LQDist + LQ2Dist + RQ1Dist + RQ2Dist) < (MaxDist))
                            {
                                long exactMatchCount = 0;

                                // Compare characters one by one using current genome
                                 //bool exactMatch = true;
                                for (long j = 0; j < ReadLen; j++)
                                {
                                    char s = currentSampleGenome[actualReadPos + j];
                                    char r = genomeData.referenceGenome[i + j];
                                     // If either is 'N' or they match, count it as a match
                                    // if (s == 'N' || r == 'N' || s == r)

                                    if (s == r)
                                    {
                                        exactMatchCount++;
                                    }
                                     // else {
                                       //     exactMatch = false;
                                       //     break; // Stop as soon as a mismatch is found
                                    // }
                                }
                                // if (exactMatch)

                                if (exactMatchCount > (ReadLen - MaxDist  ))
                                {
                                    pthread_mutex_lock(&candid_counter_mutex);
                                    candid_counter++;

                                    // Write to CSV file with mutex protection
                                    pthread_mutex_lock(&csv_mutex);
                                    csv_file << threadArgs->genomeFile << ","
                                             << readInfos[Readindex].name << ","
                                             << ReadLen << ","
                                             << i << ","
                                             << exactMatchCount << ","
                                             << strandType << "\n";
                                    pthread_mutex_unlock(&csv_mutex);

                                    pthread_mutex_unlock(&candid_counter_mutex);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    pthread_exit(NULL);
}

// Function to extract filename from full path
string getFilenameFromPath(const string &path)
{
    size_t lastSlash = path.find_last_of("/\\");
    if (lastSlash == string::npos)
    {
        return path;
    }
    return path.substr(lastSlash + 1);
}

int main(int argc, char **argv)
{
    // Open the log file
    ofstream logFile;
    logFile.open("command_output_information_new.txt", ios::out | ios::app);

    if (!logFile.is_open())
    {
        cerr << "Failed to open command_output_information.txt for writing" << endl;
        return 1;
    }

    long RefernceGenomeLength;
    long SampleGenomeLength;
    long SampleReadCount;
  // Input FASTQ: first command-line argument (default: sample.fastq in the working directory).
  string SampleFile = (argc > 1) ? string(argv[1]) : string("sample.fastq");
   

    logFile << "\n ******************************* \n all references:code file: CountExactMatch (if (exactMatch ))  with Reverse Complement\n";
    logFile << "Starting Sample! \n";

    cout << "Starting Sample! \n";
    int cpu_count = CPU_count_func() - 6;
    logFile << "CPU count: " << cpu_count << std::endl;

    // Extract just the filename
    size_t lastSlash = SampleFile.find_last_of("/\\");
    std::string fileName = (lastSlash != std::string::npos) ? SampleFile.substr(lastSlash + 1) : SampleFile;

    // Remove extension
    size_t lastDot = fileName.find_last_of(".");
    std::string baseName = (lastDot != std::string::npos) ? fileName.substr(0, lastDot) : fileName;

    logFile << "SampleFile: " << SampleFile << "\n";
    cout << "SampleFile: " << SampleFile << "\n";

    time_t start_sample, end_sample;
    time(&start_sample);

    // Convert to local time
    struct tm *localTime2 = localtime(&start_sample);

    // Print the time in HH:MM:SS format
    logFile << "sample Start time: "
            << std::put_time(localTime2, "%H:%M:%S")
            << std::endl;

    cout << "sample start time: " << std::put_time(localTime2, "%H:%M:%S") << "\n";

    SampleReadCount = getFileLineCount(SampleFile) / 4;
    logFile << "SampleReadCount: " << SampleReadCount << "\n";

    long *SampleReadsLength = (long *)malloc((SampleReadCount + 1) * sizeof(long));

    // Add arrays to store read positions in both forward and RC genomes
    long *sampleReadPositions = (long *)malloc((SampleReadCount + 1) * sizeof(long));
    long *sampleReadPositionsRC = (long *)malloc((SampleReadCount + 1) * sizeof(long));

    // Modified call to read sample genome with reverse complement
    pair<char *, char *> genomeResults = ReadSampleGenomeWithRC(SampleFile, SampleGenomeLength,
                                                                SampleReadsLength, sampleReadPositions,
                                                                sampleReadPositionsRC, logFile);

    if (!genomeResults.first || !genomeResults.second)
    {
        logFile << "Error: Failed to read sample genome" << endl;
        free(SampleReadsLength);
        free(sampleReadPositions);
        free(sampleReadPositionsRC);
        logFile.close();
        return 1;
    }

    // Store both forward and RC genome characters
    genomeData.sampleGenome = genomeResults.first;
    genomeData.sampleGenomeRC = genomeResults.second;
    genomeData.samplePositions = sampleReadPositions;
    genomeData.samplePositionsRC = sampleReadPositionsRC;

    // Allocate memory for forward strand nucleotide arrays
    Sample_A = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));
    Sample_C = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));
    Sample_G = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));
    Sample_T = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));

    // Allocate memory for RC strand nucleotide arrays
    Sample_A_RC = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));
    Sample_C_RC = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));
    Sample_G_RC = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));
    Sample_T_RC = (long *)malloc((SampleGenomeLength + 1) * sizeof(long));

    // Check memory allocation for forward strand
    if (!Sample_A || !Sample_C || !Sample_G || !Sample_T)
    {
        logFile << "Error: Failed to allocate memory for sample nucleotide arrays" << endl;
        free(SampleReadsLength);
        free(sampleReadPositions);
        free(sampleReadPositionsRC);
        free(genomeResults.first);
        free(genomeResults.second);
        if (Sample_A)
            free(Sample_A);
        if (Sample_C)
            free(Sample_C);
        if (Sample_G)
            free(Sample_G);
        if (Sample_T)
            free(Sample_T);
        logFile.close();
        return 1;
    }

    // Check memory allocation for RC strand
    if (!Sample_A_RC || !Sample_C_RC || !Sample_G_RC || !Sample_T_RC)
    {
        logFile << "Error: Failed to allocate memory for RC sample nucleotide arrays" << endl;
        free(SampleReadsLength);
        free(sampleReadPositions);
        free(sampleReadPositionsRC);
        free(genomeResults.first);
        free(genomeResults.second);
        free(Sample_A);
        free(Sample_C);
        free(Sample_G);
        free(Sample_T);
        if (Sample_A_RC)
            free(Sample_A_RC);
        if (Sample_C_RC)
            free(Sample_C_RC);
        if (Sample_G_RC)
            free(Sample_G_RC);
        if (Sample_T_RC)
            free(Sample_T_RC);
        logFile.close();
        return 1;
    }

    // Initialize forward strand arrays
    for (long i = 0; i < SampleGenomeLength + 1; i++)
    {
        *(Sample_A + i) = 0;
        *(Sample_C + i) = 0;
        *(Sample_G + i) = 0;
        *(Sample_T + i) = 0;
    }

    // Initialize RC strand arrays
    for (long i = 0; i < SampleGenomeLength + 1; i++)
    {
        *(Sample_A_RC + i) = 0;
        *(Sample_C_RC + i) = 0;
        *(Sample_G_RC + i) = 0;
        *(Sample_T_RC + i) = 0;
    }

    // Extract genome maps for both forward and RC
    Extract_GenomeMap(genomeData.sampleGenome, Sample_A, Sample_C, Sample_G, Sample_T);
    Extract_GenomeMap(genomeData.sampleGenomeRC, Sample_A_RC, Sample_C_RC, Sample_G_RC, Sample_T_RC);

    time(&end_sample);
    logFile << "time to process sample: " << double(end_sample - start_sample) << "\n";

    std::vector<std::string> ReferenceGenomes;
    // Reference directory with *.fna files: second argument (default: references).
    std::string references_dir = (argc > 2) ? std::string(argv[2]) : std::string("references");

    try {
    // Check if directory exists
    if (!fs::exists(references_dir)) {
        std::cerr << "Directory does not exist: " << references_dir << std::endl;
        return 1;
    }
    
    // Iterate through directory and collect .fna files
    for (const auto& entry : fs::directory_iterator(references_dir)) {
        if (entry.is_regular_file()) {
            std::string filename = entry.path().filename().string();
            // Check if file has .fna extension
            if (filename.size() >= 4 && 
                filename.substr(filename.size() - 4) == ".fna") {
                ReferenceGenomes.push_back(entry.path().string());
            }
        }
    }
    
    // Sort the paths for consistent ordering
    std::sort(ReferenceGenomes.begin(), ReferenceGenomes.end());
    
    logFile << "Found " << ReferenceGenomes.size() << " reference genomes\n";
    
} catch (const fs::filesystem_error& e) {
    std::cerr << "Filesystem error: " << e.what() << std::endl;
    return 1;
}

std::string merge_file_output = "allReferences_withRC_exactmatchMaxDist" + std::to_string(MaxDist) + "_" + baseName + ".csv";
csv_file.open(merge_file_output);
csv_file << "GenomeFile,ReadName,ReadLength,ReferenceIndex,ExactMatchCount,Strand\n";
logFile << "merge_file_output: " << merge_file_output << "\n";

// Initialize mutexes
pthread_mutex_init(&csv_mutex, NULL);
pthread_mutex_init(&candid_counter_mutex, NULL);

for (string GenomeFile : ReferenceGenomes)
{


    
        time_t start, end;
        time(&start);

        // Convert to local time
        struct tm *localTime1 = localtime(&start);

        // Print the time in HH:MM:SS format
        logFile << "Start time: "
                << std::put_time(localTime1, "%H:%M:%S")
                << std::endl;

        char *GenomeContent = ReadReferenceGenome(GenomeFile, RefernceGenomeLength);

        if (!GenomeContent)
        {
            logFile << "Error: Failed to read reference genome: " << GenomeFile << endl;
            continue;
        }

        // Store reference genome
        genomeData.referenceGenome = GenomeContent;

        Ref_A = (long *)malloc((RefernceGenomeLength + 1) * sizeof(long));
        Ref_C = (long *)malloc((RefernceGenomeLength + 1) * sizeof(long));
        Ref_G = (long *)malloc((RefernceGenomeLength + 1) * sizeof(long));
        Ref_T = (long *)malloc((RefernceGenomeLength + 1) * sizeof(long));

        // Check memory allocation
        if (!Ref_A || !Ref_C || !Ref_G || !Ref_T)
        {
            logFile << "Error: Failed to allocate memory for reference nucleotide arrays" << endl;
            if (Ref_A)
                free(Ref_A);
            if (Ref_C)
                free(Ref_C);
            if (Ref_G)
                free(Ref_G);
            if (Ref_T)
                free(Ref_T);
            free(GenomeContent);
            continue;
        }

        for (long i = 0; i < RefernceGenomeLength + 1; i++)
        {
            *(Ref_A + i) = 0;
            *(Ref_C + i) = 0;
            *(Ref_G + i) = 0;
            *(Ref_T + i) = 0;
        }

        Extract_GenomeMap(GenomeContent, Ref_A, Ref_C, Ref_G, Ref_T);

        candid_counter = 0;

        int num_threads = cpu_count;
        pthread_t threads[num_threads * 2]; // Double threads for both strands
        ThreadArgs thread_args[num_threads * 2];
        long reads_per_thread = SampleReadCount / num_threads;
        long remainingReads = SampleReadCount % num_threads;
        long start_idx = 0;

        // Extract just the filename from the full path
        size_t lastSlash = GenomeFile.find_last_of("/\\");
        string genomeFileName = GenomeFile.substr(lastSlash + 1);

        // Create threads for forward strand
        for (int i = 0; i < num_threads; i++)
        {
            thread_args[i].thread_id = i;
            thread_args[i].start_read = start_idx;
            long end_idx = start_idx + reads_per_thread + (i < remainingReads ? 1 : 0);
            thread_args[i].end_read = end_idx;
            thread_args[i].SampleReadsLength = SampleReadsLength;
            thread_args[i].RefernceGenomeLength = RefernceGenomeLength;
            thread_args[i].SampleGenomeLength = SampleGenomeLength;
            thread_args[i].Ref_A = Ref_A;
            thread_args[i].Ref_C = Ref_C;
            thread_args[i].Ref_G = Ref_G;
            thread_args[i].Ref_T = Ref_T;
            thread_args[i].genomeFile = genomeFileName;
            thread_args[i].isReverseComplement = false; // Forward strand

            pthread_create(&threads[i], NULL, processReads, (void *)&thread_args[i]);
            start_idx = end_idx;
        }

        // Create threads for reverse complement strand
        start_idx = 0;
        for (int i = 0; i < num_threads; i++)
        {
            int idx = num_threads + i; // Offset for RC threads
            thread_args[idx].thread_id = idx;
            thread_args[idx].start_read = start_idx;
            long end_idx = start_idx + reads_per_thread + (i < remainingReads ? 1 : 0);
            thread_args[idx].end_read = end_idx;
            thread_args[idx].SampleReadsLength = SampleReadsLength;
            thread_args[idx].RefernceGenomeLength = RefernceGenomeLength;
            thread_args[idx].SampleGenomeLength = SampleGenomeLength;
            thread_args[idx].Ref_A = Ref_A;
            thread_args[idx].Ref_C = Ref_C;
            thread_args[idx].Ref_G = Ref_G;
            thread_args[idx].Ref_T = Ref_T;
            thread_args[idx].genomeFile = genomeFileName;
            thread_args[idx].isReverseComplement = true; // Reverse complement strand

            pthread_create(&threads[idx], NULL, processReads, (void *)&thread_args[idx]);
            start_idx = end_idx;
        }

        // Wait for all threads (both forward and RC)
        for (int i = 0; i < num_threads * 2; i++)
        {
            pthread_join(threads[i], NULL);
        }

        time(&end);
        double time_taken = double(end - start);
        logFile << "MaxDist: " << MaxDist << "\n";
        logFile << "Reference File: " << GenomeFile
                << "\nCandidates (FWD+RC): " << candid_counter
                << "\nTime taken by program is : " << fixed << time_taken << " sec"
                << "\n"
                << "end of reference genome" << endl;
        cout << "Reference File: " << GenomeFile << endl;

        free(Ref_A);
        free(Ref_C);
        free(Ref_G);
        free(Ref_T);
        free(GenomeContent);
    }

    // Cleanup
    pthread_mutex_destroy(&candid_counter_mutex);
    pthread_mutex_destroy(&csv_mutex);
    csv_file.close();

    // Free forward strand arrays
    free(Sample_A);
    free(Sample_C);
    free(Sample_G);
    free(Sample_T);

    // Free RC strand arrays
    free(Sample_A_RC);
    free(Sample_C_RC);
    free(Sample_G_RC);
    free(Sample_T_RC);

    free(SampleReadsLength);
    free(sampleReadPositions);
    free(sampleReadPositionsRC);
    free(genomeData.sampleGenome);
    free(genomeData.sampleGenomeRC);

    time(&end_sample);

    // Convert to local time
    struct tm *localTime = localtime(&end_sample);

    // Print the time in HH:MM:SS format
    logFile << "end time of running: "
            << std::put_time(localTime, "%H:%M:%S")
            << std::endl;

    logFile << ".\t time of running for sample: " << double(end_sample - start_sample) << "\n";
    logFile << "\nFinish -> Done!\n";
    cout << "end time of running: "
         << std::put_time(localTime, "%H:%M:%S")
         << std::endl;
    cout << "\nFinish -> Done! end of processing sample\n";
    // Close the log file
    logFile.close();

    return 0;
}