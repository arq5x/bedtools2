/*
 * FileRecordMergeMgr.cpp
 *
 *  Created on: Mar 19, 2014
 *      Author: nek3d
 */


#include "FileRecordMergeMgr.h"

FileRecordMergeMgr::FileRecordMergeMgr(const string & filename)
: FileRecordMgr(filename),
  _desiredStrand(ANY_STRAND),
  _maxDistance(0),
  _obeySplits(false),
  _splitBlockMgr(NULL),
  _splitRecordMgr(NULL),
  _nextUnsplitRec(NULL),
  _splitRawEof(false)
{
}

FileRecordMergeMgr::~FileRecordMergeMgr()
{
	while (!_splitBlockQueue.empty()) {
		deleteRecord(_splitBlockQueue.top());
		_splitBlockQueue.pop();
	}
	if (_nextUnsplitRec != NULL) {
		FileRecordMgr::deleteRecord(_nextUnsplitRec);
		_nextUnsplitRec = NULL;
	}
	delete _splitBlockMgr;
	_splitBlockMgr = NULL;
	delete _splitRecordMgr;
	_splitRecordMgr = NULL;
}

bool FileRecordMergeMgr::useSplitBlocks() const
{
	return _obeySplits &&
		(_recordType == FileRecordTypeChecker::BED12_RECORD_TYPE ||
		 _recordType == FileRecordTypeChecker::BAM_RECORD_TYPE);
}

Record *FileRecordMergeMgr::allocateOutputRecord()
{
	if (useSplitBlocks()) {
		if (_splitRecordMgr == NULL) {
			_splitRecordMgr = new RecordMgr(FileRecordTypeChecker::BED6_RECORD_TYPE, _freeListBlockSize);
		}
		return _splitRecordMgr->allocateRecord();
	}
	return _recordMgr->allocateRecord();
}

void FileRecordMergeMgr::enqueueSplitBlocks(Record *rawRec)
{
	if (rawRec == NULL) {
		return;
	}
	if (rawRec->isUnmapped()) {
		FileRecordMgr::deleteRecord(rawRec);
		return;
	}
	if (_splitBlockMgr == NULL) {
		_splitBlockMgr = new BlockMgr();
	}
	if (_splitRecordMgr == NULL) {
		_splitRecordMgr = new RecordMgr(FileRecordTypeChecker::BED6_RECORD_TYPE, _freeListBlockSize);
	}

	RecordKeyVector blocks(rawRec);
	bool mustDelete = false;
	_splitBlockMgr->getBlocks(blocks, mustDelete);

	for (RecordKeyVector::iterator_type iter = blocks.begin(); iter != blocks.end(); iter = blocks.next()) {
		const Record *block = *iter;
		Record *copy = _splitRecordMgr->allocateRecord();
		copy->setFileIdx(rawRec->getFileIdx());
		copy->setChrName(rawRec->getChrName());
		copy->setChromId(rawRec->getChromId());
		copy->setStartPos(block->getStartPos());
		copy->setEndPos(block->getEndPos());
		copy->setStrand(rawRec->getStrand());
		copy->setFileRecordManager(this);
		_splitBlockQueue.push(copy);
	}

	if (mustDelete) {
		_splitBlockMgr->deleteBlocks(blocks);
	}
	FileRecordMgr::deleteRecord(rawRec);
}

Record *FileRecordMergeMgr::getNextRawRecord()
{
	if (!useSplitBlocks()) {
		return FileRecordMgr::getNextRecord();
	}

	while (true) {
		while (_nextUnsplitRec == NULL && !_splitRawEof) {
			_nextUnsplitRec = FileRecordMgr::getNextRecord();
			if (_nextUnsplitRec == NULL) {
				_splitRawEof = true;
			} else if (_nextUnsplitRec->isUnmapped()) {
				FileRecordMgr::deleteRecord(_nextUnsplitRec);
				_nextUnsplitRec = NULL;
			}
		}

		if (_splitBlockQueue.empty()) {
			if (_nextUnsplitRec == NULL) {
				return NULL;
			}
			Record *rawRec = _nextUnsplitRec;
			_nextUnsplitRec = NULL;
			enqueueSplitBlocks(rawRec);
			continue;
		}

		if (_nextUnsplitRec != NULL &&
			_nextUnsplitRec->getChrName() == _splitBlockQueue.top()->getChrName() &&
			_nextUnsplitRec->getStartPos() <= _splitBlockQueue.top()->getStartPos()) {
			Record *rawRec = _nextUnsplitRec;
			_nextUnsplitRec = NULL;
			enqueueSplitBlocks(rawRec);
			continue;
		}

		Record *topRec = _splitBlockQueue.top();
		_splitBlockQueue.pop();
		return topRec;
	}
}

//Record *FileRecordMergeMgr::allocateAndGetNextMergedRecord(WANT_STRAND_TYPE desiredStrand, int maxDistance) {
//	RecordKeyVector recList;
//	if (!allocateAndGetNextMergedRecord(recList, desiredStrand, maxDistance)) {
//		return NULL;
//	}
//	deleteAllMergedItemsButKey(recList);
//	return const_cast<Record *>(recList.getKey()); //want key to be non-const
//}

Record *FileRecordMergeMgr::getNextRecord(RecordKeyVector *recList)
{
	//clear the recList if there is one, and if it has records
	// in it.
	if (recList != NULL && !recList->allClear()) {
		deleteMergedRecord(*recList);
	}

	_mustBeForward = _desiredStrand == SAME_STRAND_FORWARD;
	_mustBeReverse = _desiredStrand == SAME_STRAND_REVERSE;

	Record *startRecord = tryToTakeFromStorage();

	// if we couldn't use a previously stored record for starters,
	//then begin with a new one that matches strand criteria.
	while (startRecord == NULL) {
		startRecord = getNextRawRecord();
		if (startRecord == NULL) { //hit EOF!!
			return NULL;
		}

		if ((_mustBeForward && (startRecord->getStrandVal() != Record::FORWARD)) || (_mustBeReverse && (startRecord->getStrandVal() != Record::REVERSE))) {
			//record is reverse, only want forward, OR record is forward, wanted reverse
			deleteRecord(startRecord);
			startRecord = NULL;
			continue;
		}
		if (startRecord->getStrandVal() == Record::UNKNOWN && _desiredStrand != ANY_STRAND) {
			//there is an unknown strand, but the user specified strandedness.
			deleteRecord(startRecord);
			startRecord = NULL;
		}
	}

	// OK!! We have a start record! Re-evaluate strand requirements for next recored.

	_mustBeForward = _desiredStrand == SAME_STRAND_FORWARD || (_desiredStrand == SAME_STRAND_EITHER && (startRecord->getStrandVal() == Record::FORWARD));
	_mustBeReverse = _desiredStrand == SAME_STRAND_REVERSE || (_desiredStrand == SAME_STRAND_EITHER && (startRecord->getStrandVal() == Record::REVERSE));
	bool mustKeepOpposite = (_desiredStrand == SAME_STRAND_EITHER);

	const string &currChrom = startRecord->getChrName();
	_foundChroms.insert(currChrom);

	bool madeComposite = false;
	if (recList != NULL) {
		recList->push_back(startRecord);
		recList->setKey(startRecord); //key of recList will just be the startRecord unless we're able to merge more.
	}

	Record::strandType currStrand = startRecord->getStrandVal();
	bool mustMatchStrand = _desiredStrand != ANY_STRAND;

	CHRPOS currEnd = startRecord->getEndPos();
	//now look for more records to merge with this one.
	//stop when they're out of range, not on the same chromosome, or we hit EOF.
	//ignore if they don't comply with strand.
	Record *nextRecord = NULL;
	while (nextRecord == NULL) {
		bool takenFromStorage = false;
		nextRecord = mustMatchStrand ? tryToTakeFromStorage(currStrand) : tryToTakeFromStorage();
		if (nextRecord == NULL) {
			nextRecord = getNextRawRecord();
		} else {
			takenFromStorage = true;
		}
		if (nextRecord == NULL) { // EOF hit
			break;
		}
		//delete any record from file with an unknown strand if we are doing stranded merge, but first check
		//that it's chrom was the same and it's not out of range. If either is true, stop scanning.
		bool mustDelete = (mustMatchStrand && nextRecord->getStrandVal() == Record::UNKNOWN);

		//check that we are still on the same chromosome.
		const string &newChrom = nextRecord->getChrName();
		if (newChrom != currChrom) { //hit a different chromosome.
			//haven't seen this chromosome before, sort order is already enforced in the base class method.
			if (!mustDelete) {
				addToStorage(nextRecord);
			} else {
				deleteRecord(nextRecord);
			}
			nextRecord = NULL;
			break;
		}

		//check whether it's in range
		CHRPOS nextStart = nextRecord->getStartPos();
		if (nextStart > currEnd + _maxDistance) {
			//no, it's out of range.
			if (!mustDelete) {
				addToStorage(nextRecord);
			} else {
				deleteRecord(nextRecord);
			}
			nextRecord = NULL;
			break;
		}

		// NOW, going back, we can delete any unknown strand records. But don't stop scanning.
		if (mustDelete) {
			deleteRecord(nextRecord);
			nextRecord = NULL;
			continue;
		}
		//if taken from file, and wrong strand, store or delete.
		if (!takenFromStorage && ((_mustBeForward && (nextRecord->getStrandVal() != Record::FORWARD)) || (_mustBeReverse && (nextRecord->getStrandVal() != Record::REVERSE)))) {
			if (mustKeepOpposite) {
				addToStorage(nextRecord);
			} else {
				deleteRecord(nextRecord);
			}
			nextRecord = NULL;
			continue; //get the next record
		}
		//ok, they're on the same chrom and in range, and the strand is good. Do a merge.
		if (recList != NULL) recList->push_back(nextRecord);
		madeComposite = true;
		CHRPOS nextEnd = nextRecord->getEndPos();
		if (nextEnd > currEnd) {
			currEnd = nextEnd;
		}
		if (recList == NULL) {
			deleteRecord(nextRecord);
		}
		nextRecord = NULL;
	}
	if (madeComposite) {
		Record *newKey = allocateOutputRecord();
		(*newKey) = (*startRecord);
		newKey->setEndPos(currEnd);
		if (recList != NULL) {
			recList->setKey(newKey);
		} else {
			deleteRecord(startRecord);
		}
		_totalMergedRecordLength += currEnd - newKey->getStartPos();
		return newKey;
	} else {
		_totalMergedRecordLength += currEnd - startRecord->getStartPos();
		return startRecord;
	}
//	_totalMergedRecordLength += (unsigned long)(recList->getKey()->getEndPos() - recList->getKey()->getStartPos());
//	return const_cast<Record *>(recList->getKey());
}

void FileRecordMergeMgr::addToStorage(Record *record) {
	//if the strand requirements are strict, and the record doesn't match,
	//store in the "round file".

	if ((_desiredStrand == SAME_STRAND_FORWARD && record->getStrandVal() != Record::FORWARD) ||
			(_desiredStrand == SAME_STRAND_REVERSE && record->getStrandVal() != Record::REVERSE) ||
			(_desiredStrand != ANY_STRAND && record->getStrandVal() == Record::UNKNOWN)) {
		deleteRecord(record);
		return;
	}
	_storedRecords.push(record);
}

Record *FileRecordMergeMgr::tryToTakeFromStorage() {
	Record *record = _storedRecords.top();
	if (record != NULL) {
		_storedRecords.pop();
	}
	return record;
}

Record *FileRecordMergeMgr::tryToTakeFromStorage(Record::strandType strand) {
	Record *record = _storedRecords.top(strand);
	if (record != NULL) {
		_storedRecords.pop(strand);
	}
	return record;
}

void FileRecordMergeMgr::deleteMergedRecord(RecordKeyVector &recList)
{
	deleteAllMergedItemsButKey(recList);
	deleteRecord(recList.getKey());
	recList.setKey(NULL);
}

void FileRecordMergeMgr::deleteRecord(const Record *record)
{
	if (record == NULL) {
		return;
	}
	if (useSplitBlocks() && _splitRecordMgr != NULL) {
		_splitRecordMgr->deleteRecord(record);
	} else {
		FileRecordMgr::deleteRecord(record);
	}
}

void FileRecordMergeMgr::deleteRecord(RecordKeyVector *keyList)
{
	if (keyList != NULL) {
		deleteRecord(keyList->getKey());
	}
}

bool FileRecordMergeMgr::eof(){
	return (_fileReader->eof() && _storedRecords.empty() && _splitBlockQueue.empty() && _nextUnsplitRec == NULL);
}


void FileRecordMergeMgr::deleteAllMergedItemsButKey(RecordKeyVector &recList) {
	//if the key is also in the list, this method won't delete it.
	for (RecordKeyVector::iterator_type iter = recList.begin(); iter != recList.end(); iter = recList.next()) {
		if (*iter == recList.getKey()) {
			continue;
		}
		deleteRecord(*iter);
	}
	recList.clearVector();
}


